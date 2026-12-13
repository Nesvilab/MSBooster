/*
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
 * implied. See the License for the specific language governing
 * permissions and limitations under the License.
 */

package transferlearn;

import allconstants.Constants;
import allconstants.FragCastCharges;
import allconstants.FragCastModels;
import allconstants.FragCastWeights;
import mainsteps.MainClass;
import mainsteps.ParameterUtils;
import modelcallers.FragCastModelCaller;
import modelcallers.FragCastProcess;
import peptideptmformatting.PTMhandler;
import peptideptmformatting.PeptideFormatter;
import readers.datareaders.FastaReader;
import transferlearn.fragcast.FragCastModelBundle;
import utils.ProteinLabels;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

import static transferlearn.Helpers.writeLibraryTsv;
import static transferlearn.Helpers.mapProteinsListToGenes;
import static utils.Print.printError;
import static utils.Print.printInfo;

/**
 * Predict a spectral library on this machine, with FragCast.
 *
 * <p>This is {@link Predictor}'s local counterpart, and deliberately its mirror image: the same
 * flags, the same peptide sources, the same output files, the same {@code --model} zip. What differs
 * is everything on the other side of the flags. {@link Predictor} uploads peptides to a prediction
 * server, waits in its queue and downloads the result; this runs the FragCast executable in a
 * subprocess. No URL, no API key, nothing leaves the machine. Between them the two cover the same
 * job, so a caller chooses a backend by choosing a class name and, for the server, adding
 * credentials.
 *
 * <p>One difference is real rather than cosmetic, and it comes from FragCast rather than from
 * here: there is <b>no MGF</b>. FragCast writes {@code tsv} and {@code parquet} only, and the MGF
 * the server returns is written by the server itself - there is no parquet-to-MGF converter on this
 * side to stand in for it. Neither predictor takes a per-property flag: one {@code build-library}
 * run predicts retention time, ion mobility and MS2 together, and all three are kept.
 *
 * <p>Protein labels come from the input either way. A headered FragCast input may carry a
 * {@code proteins} column, so {@link #writeFragCastInput} passes the peptide list's straight through
 * and {@code PinReader.createFragCastList} carries the pin files' own, exactly as the AlphaPeptDeep
 * writer beside it does. FragCast fills {@code ProteinId}, {@code AllMappedProteins} and
 * {@code Proteotypic} from it, and nothing here labels the library afterwards. The two gene columns
 * of a library.tsv are the exception: they come from the FASTA, because a predictor can only read
 * an entry name off the protein label, and FragCast's Parquet library does not carry them at all.
 *
 * <p>What the library records about itself - the enzyme FragDIA digests with among it - travels in
 * its Parquet footer, as the key-value pairs of the {@code --meta} file ({@link MetaFile}). The path
 * is forwarded to FragCast's {@code build-library}, which writes the pairs into the footer, and the
 * one rewrite this side may make of the library ({@link #toLibrarySchema}) writes the same pairs.
 * {@code --fasta} is not forwarded: it is read here, for gene names, and nowhere else.
 */
public class FragCastPredictor {
    /** Flags that belong to the server workflow, refused here rather than quietly ignored. */
    private static final List<String> SERVER_FLAGS = Arrays.asList(
            "--url", "--urlTransferLearn", "--urlPredict", "--api-key");

    private static void errorMessage() {
        printError("Usage: java -cp MSBooster.jar transferlearn.FragCastPredictor " +
                "--paramsList <msbooster parameters> " +
                "--output-format <parquet|librarytsv> " +
                "optional: --model <model.zip> --output-dir <dir> --basename <stem> --fasta <fasta> " +
                "--peptide-list-to-predict <peptides.parquet> --min-charge <int> --max-charge <int> " +
                PrecursorMzRange.USAGE + " " +
                "--decoy-prefix <tag> --keep-decoys <0|1> --custom-mods <spec> " +
                MetaFile.USAGE);
        printError("--fasta <fasta>: required for librarytsv output, whose gene names come from it.");
        printError(PrecursorMzRange.MIN_FLAG + ", " + PrecursorMzRange.MAX_FLAG + ": with " +
                "--peptide-list-to-predict, predict only the precursors inside this m/z range (both ends " +
                "included; each optional, no limit by default).");
        printError(MetaFile.FORMAT_USAGE);
        printError("Example: java -cp MSBooster.jar transferlearn.FragCastPredictor " +
                "--paramsList msbooster_params.txt --model FragCast-finetuned.zip " +
                "--peptide-list-to-predict peptide_list.parquet --fasta proteome.fasta " +
                "--output-format librarytsv --basename fragpipe-predicted-library " +
                "--meta fragcast.meta");
        printError("For server-based prediction, use transferlearn.Predictor instead.");
        System.exit(1);
    }

    public static void main(String[] args) throws Exception {
        //the whole step, for the time on its last line
        final long startTime = System.nanoTime();
        Locale.setDefault(Locale.US);
        //a bad parameter is a FatalException with a message, printed as one line; a bug keeps its trace
        Thread.setDefaultUncaughtExceptionHandler((t, e) -> {
            MainClass.printFatal(e);
            System.exit(1);
        });

        if (args.length % 2 != 0) {
            printError("Malformed arguments, args of length " + args.length);
            errorMessage();
        }

        String params = "";
        String model = "";
        String peptideList = "";
        String fasta = "";
        String outputDir = "";
        String basename = "";
        String outputFormat = "parquet";
        String keepDecoys = "1"; //as Predictor defaults it, and as Constants.keepDecoys defaults
        String decoyTag = "rev_";
        int minCharge = 2;
        int maxCharge = 3;
        String customMods = null; //null: no --custom-mods, so the parameter file decides
        final MetaFile meta = new MetaFile();
        final PrecursorMzRange mzRange = new PrecursorMzRange();

        for (int i = 0; i < args.length; i += 2) {
            if (SERVER_FLAGS.contains(args[i])) {
                printError(args[i] + " belongs to the server-based prediction in " +
                        "transferlearn.Predictor. This workflow runs entirely on this machine and " +
                        "contacts no server.");
                System.exit(1);
            }
            switch (args[i]) {
                case "--paramsList":
                    params = args[i + 1];
                    break;
                case "--model":
                    model = args[i + 1];
                    break;
                case "--peptide-list-to-predict":
                    peptideList = args[i + 1];
                    //without this the run has no output directory of its own: requirePinMzml is
                    //false on this path, so updateOutputDirectory falls back to this field and an
                    //empty one would put spectraRT at the root of the filesystem
                    Constants.peptideListDirectory = new File(args[i + 1]).getParent();
                    break;
                case "--fasta":
                    fasta = args[i + 1];
                    break;
                case MetaFile.FLAG:
                    try {
                        meta.accept(args[i + 1]);
                    } catch (IllegalArgumentException e) {
                        printError(e.getMessage());
                        errorMessage();
                    }
                    break;
                case "--output-dir":
                    outputDir = args[i + 1];
                    File directory = new File(outputDir);
                    if (!directory.exists()) {
                        directory.mkdirs();
                    }
                    break;
                case "--basename":
                    basename = args[i + 1];
                    break;
                case "--output-format":
                    outputFormat = args[i + 1];
                    break;
                case "--keep-decoys":
                    keepDecoys = args[i + 1];
                    break;
                case "--decoy-prefix":
                    decoyTag = args[i + 1];
                    break;
                case "--min-charge":
                    minCharge = Integer.parseInt(args[i + 1]);
                    break;
                case "--max-charge":
                    maxCharge = Integer.parseInt(args[i + 1]);
                    break;
                case PrecursorMzRange.MIN_FLAG:
                case PrecursorMzRange.MAX_FLAG:
                    try {
                        mzRange.accept(args[i], args[i + 1]);
                    } catch (IllegalArgumentException e) {
                        printError(e.getMessage());
                        errorMessage();
                    }
                    break;
                case "--custom-mods":
                    //What reaches FragCast is the string itself, as its own --custom-mods
                    //(FragCastProcess.customModsArgs): FragCast resolves a peptide's delta masses
                    //against those entries, then the ones a fine-tuned --model carries, then its
                    //UniMod table, and a mass in none of them is predicted as an unmodified residue,
                    //its mass still counting for m/z. FragCast 0.11.0 or newer stores a fine-tune's
                    //custom mods in the model it exports and registers them itself, so the flag is
                    //optional here, and FragPipe passes it only to the server-side Predictor, which
                    //maps every mass before uploading; a model an older FragCast fine-tuned is the
                    //one that still needs it here. The string is handed on as a command-line override
                    //of FragCastCustomMods, like everything else this command line names, since the
                    //parameter file is applied after this loop (see createInputFiles). The mod
                    //tables are rebuilt as well, as the server-side Predictor rebuilds them, for
                    //MSBooster's own notations of a modified peptide.
                    customMods = args[i + 1];
                    Helpers.customModsStringToTsv(args[i + 1]);
                    PTMhandler.unimodToModMassAll = PTMhandler.makeUnimodToModMassAll(false);
                    PTMhandler.AAunimodToModMassAll = PTMhandler.makeUnimodToModMassAll(true);
                    PTMhandler.AAunimodToModMassAllKeys = PTMhandler.AAunimodToModMassAll.keySet();
                    PTMhandler.aamassToAlphapeptdeep = PTMhandler.makeModAAmassToAlphapeptdeep();
                    break;
                default:
                    printError("Unknown argument " + args[i]);
                    errorMessage();
                    break;
            }
        }

        if (params.isEmpty()) {
            printError("--paramsList is required.");
            errorMessage();
        }
        try {
            mzRange.check(!peptideList.isEmpty());
        } catch (IllegalArgumentException e) {
            printError(e.getMessage());
            System.exit(1);
        }
        //Read now, so a meta file that cannot be used stops the run before anything is predicted.
        //FragCast writes the footer, but a library toLibrarySchema has to convert gets it from DuckDB
        //here, which cannot record every pair FragCast can - and whether there is one to convert is
        //known only once FragCast has written it - so the pairs are checked against DuckDB now.
        try {
            meta.read();
            meta.checkWritable();
        } catch (IllegalArgumentException e) {
            printError(e.getMessage());
            System.exit(1);
        }
        if (outputFormat.equals("mgf")) {
            printError("FragCast writes tsv and parquet only, so it cannot produce an MGF library. " +
                    "Choose parquet or librarytsv, or predict with transferlearn.Predictor " +
                    "against a prediction server.");
            System.exit(1);
        }
        final boolean annotated = outputFormat.equals("librarytsv");
        if (!annotated && !outputFormat.equals("parquet")) {
            printError("Unknown output format " + outputFormat + ". Must be parquet or librarytsv.");
            System.exit(1);
        }
        if (annotated && fasta.isEmpty()) {
            printError("--fasta is required for " + outputFormat + " output.");
            System.exit(1);
        }

        printInfo(Constants.versionNumber + " FragCast Local Library Prediction");

        //Read before createInputFiles because the pin path hands MainClass explicit model overrides
        //- whatever follows --paramsList wins - so the file's own fast choice has to be captured
        //here and forwarded, not recovered from Constants afterwards.
        final boolean fastRequested = requestsFastSpecModel(params);

        //Everything the command line names is handed on as a command-line override rather than
        //written into Constants here. processCommandLineInputs applies the parameter file the moment
        //it reads --paramsList and whatever follows overrides it, so assigning a static first would
        //simply be undone: the shipped template carries an empty "FragCastModelZip =" line, and an
        //empty value is a value.
        final File inputFile = createInputFiles(peptideList, params, keepDecoys, model, decoyTag,
                customMods, minCharge, maxCharge, mzRange, fastRequested);
        if (mzRange.leftNothing()) {
            printError("No precursor of " + peptideList + " is inside the precursor m/z range " +
                    mzRange.describe() + ", so there is nothing to predict.");
            System.exit(1);
        }
        if (outputDir.isEmpty()) {
            outputDir = inputFile.getParent();
        }
        if (basename.isEmpty()) {
            basename = model.isEmpty() ? "fragcast_predict" : stripZip(new File(model).getName());
        }
        //Split now that the parameter file has been applied, so options FragCast could not be
        //handed stop the run with the parameter named, before last run's library is cleared away.
        try {
            FragCastModelCaller.libraryCmdOpts();
        } catch (IllegalArgumentException e) {
            printError(e.getMessage());
            System.exit(1);
        }

        //the weights the bundle supplied, or the pretrained ones when no bundle was named
        final FragCastWeights weights = FragCastWeights.fromConstants();
        //what the file asked for, not Constants: the pin path just overrode Constants.spectraModel
        //with what was forwarded, and the peptide-list path applied the file's own casing - the
        //pre-read value is the one answer both paths agree on
        final boolean fast = fastRequested;

        //Clear last run's outputs first. FragCast's COPY overwrites, but a library left from an
        //earlier run under a format this one is not writing would sit there looking current, and
        //the server path clears the same files for the same reason.
        for (String extension : new String[]{".parquet", ".tsv"}) {
            final File stale = new File(outputDir, basename + extension);
            if (stale.isFile() && !stale.delete()) {
                printError("Could not remove the previous " + stale + "; delete it and run again.");
                System.exit(1);
            }
        }

        //One input file, so one FragCast run. The server path splits its uploads at 500000 peptides
        //because the server takes one job per upload; a local subprocess has no such ceiling, and
        //splitting would only make the model be loaded more than once.
        //FragCast predicts into a parquet library either way; for a librarytsv run it is left beside
        //the library.tsv, and it is the one that records the --meta footer
        final File merged = new File(outputDir, basename + ".parquet");
        final List<String> command = FragCastModelCaller.buildLibraryCommand(
                inputFile.getAbsolutePath(), merged.getAbsolutePath(), fast, weights,
                libraryArgs(meta, mzRange));
        final FragCastProcess.Result result;
        try {
            result = FragCastModelCaller.predictLibrary(command);
        } catch (IOException e) {
            //a wrong FragCast path, most often: "Cannot run program ..." already says what to fix
            printError("Could not run FragCast: " + e.getMessage());
            System.exit(1);
            return;
        }
        if (!result.succeeded() || !merged.isFile()) {
            //everything FragCast said is already on the console, streamed as it ran - repeating the
            //tail here would only print it twice. What it never said is the command that was run
            //and what the code means; the command is printed only here, on failure.
            printError(result.succeeded()
                    ? "FragCast exited with code 0 but wrote no library to " + merged + ": " +
                    FragCastProcess.displayCommand(command)
                    : FragCastModelCaller.failure(result, command));
            System.exit(1);
        }

        //From here on this run takes the same code the server path runs: the library is put into the
        //schema everything downstream reads, which is the server's plus the two columns only FragCast
        //can fill. The converter reads whatever its input holds, so one path serves both. A library
        //it rewrites gets the footer FragCast was asked to write, since the rewrite drops FragCast's.
        toLibrarySchema(merged, meta.footer());

        if (!annotated) {
            printInfo("Wrote library to " + merged.getAbsolutePath() + " in " + secondsSince(startTime));
            System.exit(0);
        }

        //The gene names come from the FASTA, not from the predictor - neither backend returns them.
        final FastaReader fastaReader = new FastaReader(fasta);
        fastaReader.mapProtToGene();
        //With --peptide-list the labels are in that file; without it the peptides came from this
        //job's pin files, and the only place carrying their proteins is the input written for
        //FragCast. The server path branches the same way, on its own generated input.
        final HashMap<String, String> protMap = mapProteinsListToGenes(
                peptideList.isEmpty() ? inputFile.getAbsolutePath() : peptideList,
                fastaReader.protToGene);

        final String tsv = new File(outputDir, basename + ".tsv").getAbsolutePath();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            writeLibraryTsv(merged.getAbsolutePath(), tsv, protMap, conn);
        }
        printInfo("Wrote library to " + tsv + " in " + secondsSince(startTime));
        System.exit(0);
    }

    /** The time since {@code startNanos}, in seconds to one decimal, as a result line states it. */
    private static String secondsSince(long startNanos) {
        return String.format(Locale.US, "%.1fs", (System.nanoTime() - startNanos) / 1e9);
    }

    /**
     * The peptides to predict, written in FragCast's input dialect.
     *
     * <p>Two sources, the same two {@link Predictor} accepts. With a peptide list, every precursor is
     * already named and only needs reformatting. Without one, the peptides are whatever this run's
     * pin files hold, which is what {@code MainClass} already knows how to collect - so it is asked
     * to collect them and stop, exactly as the server path asks it to.
     */
    private static File createInputFiles(String peptideList, String params, String keepDecoys,
                                           String model, String decoyTag, String customMods,
                                           int minCharge, int maxCharge,
                                           PrecursorMzRange mzRange, boolean fast)
            throws Exception {
        if (peptideList.isEmpty()) {
            //MainClass only writes the input here and returns; the library is predicted by main
            //afterwards, from the Constants this run leaves - FragCastCustomMods among them. run,
            //not main: this step has printed its own version line
            MainClass.run(pinPathArgs(params, keepDecoys, model, decoyTag, customMods, fast));
            return new File(Constants.spectraRTPrefix + ".tsv");
        }

        final HashMap<String, String> paramsMap = new HashMap<>();
        ParameterUtils.processCommandLineInputs(
                peptideListArgs(params, keepDecoys, model, decoyTag, customMods), paramsMap);
        ParameterUtils.updateConstants(paramsMap);
        try {
            FragCastModelBundle.applyToConstants();
        } catch (IOException e) {
            //a bundle that cannot be used is bad input, and the message says what is wrong with it
            printError(e.getMessage());
            System.exit(1);
        }

        final File out = new File(Constants.spectraRTPrefix + ".tsv");
        writeFragCastInput(peptideList, out, minCharge, maxCharge, mzRange);
        return out;
    }

    /**
     * Arguments for the run that collects this job's peptides out of its pin files.
     *
     * <p>Every one of these is also a parameter a file can name, and the file is applied the moment
     * {@code processCommandLineInputs} reads {@code --paramsList}. Whatever follows it wins, which is
     * why they are passed rather than assigned to {@link Constants} beforehand: the shipped template
     * carries an empty {@code FragCastModelZip =} line, and an empty value is a value.
     *
     * @param customMods what {@code --custom-mods} named, handed on as
     *                   {@link Constants#FragCastCustomMods}; {@code null} when it was not given,
     *                   which leaves the parameter file's own value standing
     */
    static String[] pinPathArgs(String params, String keepDecoys, String model, String decoyTag,
                                String customMods, boolean fast) {
        //The collection run must be told a FragCast model whatever the file names, but which Spec
        //variant only matters to the prediction that follows - so the file's own fast choice is
        //forwarded rather than flattened to the Conformer, keeping Constants.spectraModel saying
        //which weights this run actually loads. RT and IM stay under the plain name: only the MS2
        //weights come in a fast variant.
        final List<String> args = new ArrayList<>(Arrays.asList(
                "--paramsList", params,
                "--keepDecoys", keepDecoys,
                "--decoyPrefix", decoyTag,
                "--createPredFileOnly", "true",
                "--spectraModel", fast ? FragCastModels.FAST : FragCastModels.CONFORMER,
                "--rtModel", FragCastModels.CONFORMER,
                "--imModel", FragCastModels.CONFORMER));
        addModelZip(args, model);
        addCustomMods(args, customMods);
        return args.toArray(new String[0]);
    }

    /**
     * Does the parameter file ask for FragCast's small/fast Spec model
     * ({@code spectraModel = FragCast-Fast})? That line is how a caller with no command line into
     * FragCast - FragPipe's transfer-learning step above all - picks the Spec variant, for the
     * prediction here and for {@link FragCastLocalWorkflow}'s choice of base weights alike.
     */
    static boolean requestsFastSpecModel(String paramsList) throws java.io.IOException {
        final HashMap<String, String> fileParams = new HashMap<>();
        ParameterUtils.processCommandLineInputs(new String[]{"--paramsList", paramsList}, fileParams);
        //case-insensitively, as a rescoring run reads the same line through LowercaseModelMapper -
        //the two entry points must not disagree about what a hand-written file means
        final String spectraModel = fileParams.get("spectraModel");
        return spectraModel != null && FragCastModels.FAST.equalsIgnoreCase(spectraModel.trim());
    }

    /**
     * As above, for the run that reads a peptide list instead of this job's pin files. keepDecoys is
     * forwarded so {@code Constants.keepDecoys} says what this command line asked: the prediction
     * derives FragCast's {@code --keep-decoys} flag from it, which is what decides whether the
     * list's {@code is_decoy} rows reach the library.
     *
     * @param customMods as for {@link #pinPathArgs}
     */
    static String[] peptideListArgs(String params, String keepDecoys, String model, String decoyTag,
                                    String customMods) {
        final List<String> args = new ArrayList<>(Arrays.asList(
                "--paramsList", params,
                "--keepDecoys", keepDecoys,
                "--requirePinMzml", "false",
                "--decoyPrefix", decoyTag));
        addModelZip(args, model);
        addCustomMods(args, customMods);
        return args.toArray(new String[0]);
    }

    /**
     * What FragCast's {@code build-library} is told besides the prediction itself. First what to
     * record in the library's Parquet footer: {@code --meta} with the path exactly as this command
     * line gave it, which FragCast reads by the same rules {@link MetaFile} does. Then the precursor
     * m/z range, which the input already keeps to, so that FragCast's own m/z of a precursor at the
     * edge of the range cannot put it in the library outside it. Nothing of either when it was not
     * given, so such a run hands FragCast the command line it always had. {@code --fasta} is never
     * passed on: the gene names a {@code librarytsv} library takes from it are read here, and
     * whatever the footer says about the FASTA comes from the meta file.
     */
    static List<String> libraryArgs(MetaFile meta, PrecursorMzRange mzRange) {
        final List<String> args = new ArrayList<>(meta.builderArgs());
        args.addAll(mzRange.builderArgs());
        return args;
    }

    /**
     * Name the bundle only when there is one. Passing an empty {@code --FragCastModelZip} would
     * override a path the parameter file had legitimately set with nothing.
     */
    private static void addModelZip(List<String> args, String model) {
        if (!model.isEmpty()) {
            args.add("--FragCastModelZip");
            args.add(model);
        }
    }

    /** The parameter {@code --custom-mods} is handed on as. */
    static final String CUSTOM_MODS_PARAM = "FragCastCustomMods";

    /**
     * Name the custom modifications whenever {@code --custom-mods} was given, as
     * {@code --FragCastCustomMods}, so they outrank the parameter file's line - FragPipe names them
     * on a fine-tune's command line, and the file it writes may well carry an empty one. Unlike a
     * bundle, a given value is passed even when it is empty: the flag was given, and it says there
     * are none. When it was not given, nothing is added and the file's value stands, which is how a
     * run without the flag can still hand FragCast custom mods. FragCast is the one that parses the
     * string, so it is passed exactly as it came. {@link FragCastLocalWorkflow} names them the same
     * way.
     */
    static void addCustomMods(List<String> args, String customMods) {
        if (customMods != null) {
            args.add("--" + CUSTOM_MODS_PARAM);
            args.add(customMods);
        }
    }

    /**
     * Turn a peptide list into the two columns FragCast reads.
     *
     * <p>Everything is written to one file. The 500000-peptide split {@link PredictUtils} performs is
     * there because the prediction server takes one upload per job; a local subprocess has no such
     * ceiling, and splitting would only multiply the number of times the model is loaded.
     *
     * <p>Rows whose peptide already ends in a charge keep it. Rows that do not are expanded across
     * {@code minCharge..maxCharge}, which is what those flags mean on the server side too. Either way
     * a precursor outside {@code mzRange} is not written, and the range reports how many it left out.
     */
    static void writeFragCastInput(String peptideListParquet, File out, int minCharge, int maxCharge,
                                   PrecursorMzRange mzRange)
            throws SQLException, java.io.IOException {
        FragCastCharges.reset();
        final File parent = out.getAbsoluteFile().getParentFile();
        if (parent != null && !parent.isDirectory()) {
            parent.mkdirs();
        }

        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement();
             BufferedWriter writer = Files.newBufferedWriter(out.toPath())) {

            //The same three things the AlphaPeptDeep input carries, in FragCast's own dialect:
            //proteins is what it fills ProteinId, AllMappedProteins and Proteotypic from, and
            //is_decoy is what tells it which rows are decoys - kept in the library under
            //--keep-decoys (see FragCastModelCaller.buildCommand), left out without it. The server
            //keeps them either way; the decoy prefix on the protein labels marks them in both.
            writer.write("peptide" + "\t" + "charge" + "\t" + "proteins" + "\t" +
                    "is_decoy" + "\n");
            try (ResultSet rs = stmt.executeQuery("SELECT peptide, proteins, is_decoy FROM read_parquet('" +
                    peptideListParquet.replace("'", "''") + "')")) {
                while (rs.next()) {
                    String peptide = rs.getString("peptide");
                    final String proteins = rs.getString("proteins");
                    final boolean isDecoy = rs.getBoolean("is_decoy");
                    if (peptide == null || peptide.isEmpty()) {
                        continue;
                    }
                    //the list carries the charge glued to the end of the peptide, as the server path
                    //also finds it
                    String charge = "";
                    while (!peptide.isEmpty() && Character.isDigit(peptide.charAt(peptide.length() - 1))) {
                        charge = peptide.charAt(peptide.length() - 1) + charge;
                        peptide = peptide.substring(0, peptide.length() - 1);
                    }
                    if (charge.isEmpty()) {
                        for (int z = minCharge; z <= maxCharge; z++) {
                            writeOne(writer, peptide, String.valueOf(z), proteins, isDecoy, mzRange);
                        }
                    } else {
                        writeOne(writer, peptide, charge, proteins, isDecoy, mzRange);
                    }
                }
            }
        }
        FragCastCharges.reportSkipped("precursors");
        mzRange.report();
    }

    private static void writeOne(BufferedWriter writer, String peptide, String charge, String proteins,
                                 boolean isDecoy, PrecursorMzRange mzRange) throws java.io.IOException {
        if (!FragCastCharges.canPredict(charge)) {
            return;
        }
        //getLibraryInput carries the modifications as delta masses, which is what FragCast resolves
        //against its own UniMod table, and keeps the n and c a library marks its terminal mods with
        final PeptideFormatter pf = new PeptideFormatter(peptide, charge, "apdpred");
        if (!mzRange.admits(pf.getBase(), Integer.parseInt(charge.trim()))) {
            return;
        }
        //normalised like every other protein column MSBooster writes: a peptide list is as free to
        //terminate its labels with a ';' as MSFragger's pin is, and FragCast reads one either way as
        //"this peptide is shared" (see ProteinLabels)
        writer.write(pf.getLibraryInput() + "\t" + charge + "\t" +
                ProteinLabels.normalize(proteins) + "\t" + isDecoy + "\n");
    }

    /**
     * Put a FragCast library into the schema everything downstream reads.
     *
     * <p>That is the schema the AlphaPeptDeep server returns, plus the two columns only FragCast can
     * fill: {@code AverageExperimentalRetentionTime} and {@code AllMappedProteins}. Keeping them is
     * what makes a predicted library carry the same protein-group information as the experimental one
     * FragSpecLib writes beside it - {@code ProteinId} names the leading protein by convention, so
     * {@code AllMappedProteins} is the only place the rest of a shared peptide's group survives.
     * Their position matches that library too: both sit after {@code FragmentLossType} and before
     * {@code Proteotypic}. The server path simply has fewer columns, and the converter reads whatever
     * its input holds rather than being told which predictor produced it.
     *
     * <p>FragCast's two GENE columns are dropped instead, because they are not gene names: it reads
     * them off the protein header, so {@code sp|Q7Z4L5|TT21B_HUMAN} yields the entry mnemonic
     * {@code TT21B} where the gene is {@code TTC21B}.
     * {@link Helpers#convertParquetToLibraryTsv} puts both back from the FASTA, which is the gene name
     * a user asked for. Narrowing the shared columns is unrelated housekeeping: FragCast wrote them
     * wider than the server does. The ion mobility is narrowed with the rest, to the float the
     * server writes whenever it predicts one (it falls back to a text column only for a model with
     * no ion mobility to give) - which is also the only type FragDIA reads an ion mobility from.
     * {@code AverageExperimentalRetentionTime} is a float too, the type FragSpecLib writes its
     * measured one in; a predicted library has none to give, so it holds nulls. An older FragCast
     * wrote it as the empty text {@code ""}, and a float column that arrives as text has its empty
     * cells read as null rather than failing the cast.
     *
     * <p>Wrote, because FragCast now writes this schema itself, and a library that arrives in it is
     * left exactly as it is. The conversion is a whole pass over the file - every row read and
     * written again, six minutes of a 192-million-row library - so it is kept only for the FragCast
     * binaries that write anything else: their own 19 double-precision columns, or the 17 with the
     * text {@code AverageExperimentalRetentionTime} of the FragCast before it became a float.
     *
     * <p>A library left as it is keeps the footer FragCast wrote into it from the meta file it was
     * handed (see {@link #libraryArgs}). A COPY carries no key-value metadata over, so a rewritten
     * library is given {@code footer} instead: the same pairs, from the same file, in the same order.
     *
     * <p>A rewritten library is written beside the original and then moved over it
     * ({@link Helpers#replaceFile}), so the original is never deleted to make room: a conversion that
     * fails leaves it as it was and removes what was written, and a move that fails leaves it as it
     * was with the converted library beside it, which the error names.
     *
     * @param footer the library's Parquet footer ({@link MetaFile#footer}); empty for none
     * @throws SQLException when the library cannot be read or converted
     * @throws IOException  when the converted library cannot be moved over the original
     */
    static void toLibrarySchema(File parquet, Map<String, String> footer) throws SQLException, IOException {
        final File projected = new File(parquet.getAbsolutePath() + ".apd.parquet");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            final Map<String, String> columns = columnTypes(stmt, parquet);
            if (inLibrarySchema(columns)) {
                return;
            }
            stmt.execute("COPY (SELECT " + librarySelect(columns) +
                    " FROM read_parquet('" + sql(parquet.getAbsolutePath()) + "') " + SOURCE + ") TO '" +
                    sql(projected.getAbsolutePath()) + "' (FORMAT PARQUET" +
                    MetaFile.kvMetadataOption(footer) + ")");
        } catch (SQLException e) {
            projected.delete();
            throw e;
        }
        try {
            Helpers.replaceFile(projected, parquet);
        } catch (IOException e) {
            throw new IOException("Could not replace " + parquet + " with the converted library at " +
                    projected, e);
        }
    }

    /**
     * The library schema, column by column with its DuckDB type, in file order. One table answers
     * both questions asked of it - is this library already in the schema, and what is it cast to when
     * it is not - so the check can never wave through a file the conversion would have changed.
     */
    private static final String[][] LIBRARY_SCHEMA = {
            {"PrecursorMz", "FLOAT"}, {"ProductMz", "FLOAT"}, {"Annotation", "VARCHAR"},
            {"ProteinId", "VARCHAR"}, {"PeptideSequence", "VARCHAR"},
            {"ModifiedPeptideSequence", "VARCHAR"}, {"PrecursorCharge", "SMALLINT"},
            {"LibraryIntensity", "FLOAT"}, {"NormalizedRetentionTime", "FLOAT"},
            {"PrecursorIonMobility", "FLOAT"}, {"FragmentType", "VARCHAR"},
            {"FragmentCharge", "SMALLINT"}, {"FragmentSeriesNumber", "SMALLINT"},
            {"FragmentLossType", "VARCHAR"}, {"AverageExperimentalRetentionTime", "FLOAT"},
            {"AllMappedProteins", "VARCHAR"}, {"Proteotypic", "SMALLINT"}};

    /** The alias the library is read under, so a column of it cannot be taken for a select alias. */
    private static final String SOURCE = "lib";

    /**
     * The schema as a select list, for a library whose columns are {@code columns}. A cast to the
     * type a column already has costs nothing. A float column that arrives as text has its empty
     * cells read as null - DuckDB refuses to cast {@code ''} to a float, and an older FragCast wrote
     * {@code AverageExperimentalRetentionTime} as nothing but {@code ''}; any other text still has to
     * be a number. Each column is named through {@link #SOURCE}: unqualified, a column the file lacks
     * would bind to the alias of the same name being defined, and DuckDB would complain of a
     * self-reference where the truth is that the column is not there.
     */
    private static String librarySelect(Map<String, String> columns) {
        final StringBuilder select = new StringBuilder();
        for (String[] column : LIBRARY_SCHEMA) {
            if (select.length() > 0) {
                select.append(", ");
            }
            final String source = SOURCE + '.' + column[0];
            final boolean emptyTextIsNull = column[1].equals("FLOAT") && "VARCHAR".equals(columns.get(column[0]));
            select.append("CAST(").append(emptyTextIsNull ? "NULLIF(" + source + ", '')" : source)
                    .append(" AS ").append(column[1]).append(") AS ").append(column[0]);
        }
        return select.toString();
    }

    /**
     * The library's columns and their DuckDB types, in file order. Describing a Parquet file reads
     * its footer and none of its rows, so asking costs milliseconds whatever the library's size.
     */
    private static Map<String, String> columnTypes(Statement stmt, File parquet) throws SQLException {
        final Map<String, String> columns = new LinkedHashMap<>();
        try (ResultSet rs = stmt.executeQuery("DESCRIBE SELECT * FROM read_parquet('" +
                sql(parquet.getAbsolutePath()) + "')")) {
            while (rs.next()) {
                columns.put(rs.getString("column_name"), rs.getString("column_type"));
            }
        }
        return columns;
    }

    /**
     * Whether the library's columns are already the schema's: the same names, in the same order, in
     * the same types. Anything else - a column more, a double where a float belongs - is converted.
     */
    private static boolean inLibrarySchema(Map<String, String> columns) {
        if (columns.size() != LIBRARY_SCHEMA.length) {
            return false;
        }
        int i = 0;
        for (Map.Entry<String, String> column : columns.entrySet()) {
            if (!LIBRARY_SCHEMA[i][0].equals(column.getKey()) || !LIBRARY_SCHEMA[i][1].equals(column.getValue())) {
                return false;
            }
            i++;
        }
        return true;
    }

    private static String stripZip(String name) {
        final int i = name.lastIndexOf(".zip");
        return i == -1 ? name : name.substring(0, i);
    }

    /** Single quotes are the only thing that can break out of a DuckDB string literal. */
    private static String sql(String path) {
        return path.replace("\\", "/").replace("'", "''");
    }
}
