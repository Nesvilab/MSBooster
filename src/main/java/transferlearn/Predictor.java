package transferlearn;

import allconstants.Constants;
import peptideptmformatting.PTMhandler;
import readers.datareaders.FastaReader;
import utils.Print;

import java.io.*;
import java.net.HttpURLConnection;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.SQLException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;

import static allconstants.Constants.allowParquetMerging;
import static allconstants.Constants.versionNumber;
import static peptideptmformatting.PTMhandler.*;
import static transferlearn.Helpers.*;
import static utils.Print.printInfo;

public class Predictor {
    static Long waitTime = 5000L;

    private static void errorMessage() {
        Print.printError("Usage: java -cp MSBooster.jar src.main.java.transferlearn.Predictor " +
                "--paramsList <msbooster parameters> --api-key <key> " +
                "--url <server url> --model <path/to/model/weights> " +
                "optional: --peptide-list-to-dict <path/to/csv> --basename <output base name>  --output-dir <output directory> " +
                "--ms2 <predict ms2> --rt <predict rt> --im <predict ccs> " +
                "--min-charge <int> max-charge <int> " + PrecursorMzRange.USAGE + " " +
                "--output-format <'parquet' or 'mgf' or 'librarytsv'> " +
                "--fasta <fasta> " + MetaFile.USAGE);
        Print.printError("--fasta <fasta>: required for librarytsv output, whose gene names come from it.");
        Print.printError(PrecursorMzRange.MIN_FLAG + ", " + PrecursorMzRange.MAX_FLAG + ": with " +
                "--peptide-list-to-predict, predict only the precursors inside this m/z range (both ends " +
                "included; each optional, no limit by default).");
        Print.printError(MetaFile.FORMAT_USAGE);
        Print.printError("Example: java -cp MSBooster.jar src.main.java.transferlearn.Predictor " +
                "--paramsList msbooster_params.txt --url http://localhost:8001 --model model.zip " +
                "--ms2 true --rt true --im false --output_format mgf " +
                "(rather than the default library.tsv in parquet format, write to mgf)");
        Print.printError("Example: java -cp MSBooster.jar src.main.java.transferlearn.Predictor " +
                "--paramsList msbooster_params.txt --url http://localhost:8001 --model model.zip " +
                "(all properties set to true)");
        Print.printError("Example: java -cp MSBooster.jar src.main.java.transferlearn.Predictor " +
                "--paramsList msbooster_params.txt --url http://localhost:8001 --model model.zip " +
                "--basename predictions " +
                "(returns predictions.parquet instead of default model.parquet)");
        Print.printError("Example: java -cp MSBooster.jar src.main.java.transferlearn.Predictor " +
                "--paramsList msbooster_params.txt --url http://localhost:8001 --peptide-list-to-dict peptides.csv " +
                "--min-charge 1 --max-charge 4 " +
                "(For all peptides in peptides.csv, predicts precursors with charge 1 to 4, rather than default 2 to 3." +
                "In peptides.csv, columns must be peptide,proteins,is_decoy. " +
                "Peptides must be formatted as PEPTIDE[PTM mass]R." +
                "'is_decoy' is either 0 or 1)");
        System.exit(1);
    }

    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.US);
        Thread.setDefaultUncaughtExceptionHandler((t, e) -> {
			e.printStackTrace();
			System.exit(1);
		});

        printInfo(versionNumber + " Transfer Learned Prediction");

        //parse arguments
        if (args.length % 2 != 0) {
            Print.printError("Malformed arguments, args of length " + args.length);
            errorMessage();
        }

        String params = "";
        String peptideList = "";
        String customMods = "";
        String url = "";
        String model = "";
        String apiKey = "";
        String ms2 = "true";
        String rt = "true";
        String im = "true";
        String basename = "";
        int minCharge = 2;
        int maxCharge = 3;
        String fasta = "";
        String outputFormat = "parquet";
        String outputDir = "";
        String keepDecoys = "1";
        String decoyTag = "rev_"; //as FragCastPredictor and Constants.decoyPrefix default it
        final MetaFile meta = new MetaFile();
        final PrecursorMzRange mzRange = new PrecursorMzRange();

        for (int i = 0; i < args.length; i++) {
            switch (args[i]) {
                case "--paramsList":
                    params =  args[i + 1];
                    break;
                case "--peptide-list-to-predict":
                    peptideList = args[i + 1];
                    File file = new File(args[i + 1]);
                    Constants.peptideListDirectory = file.getParent();
                    break;
                case "--custom-mods":
                    customModsStringToTsv(args[i + 1]);
                    customMods = Constants.additionalModsFile;
                    PTMhandler.unimodToModMassAll = makeUnimodToModMassAll(false);
                    AAunimodToModMassAll = makeUnimodToModMassAll(true);
                    PTMhandler.AAunimodToModMassAllKeys = AAunimodToModMassAll.keySet();
                    PTMhandler.aamassToAlphapeptdeep = PTMhandler.makeModAAmassToAlphapeptdeep();
                    break;
                case "--url":
                    url =  args[i + 1];
                    break;
                case "--model":
                    model =  args[i + 1];
                    break;
                case "--api-key":
                    apiKey = args[i + 1];
                    break;
                case "--ms2":
                    ms2 = args[i + 1];
                    break;
                case "--rt":
                    rt = args[i + 1];
                    break;
                case "--im":
                    im = args[i + 1];
                    break;
                case "--basename":
                    basename =  args[i + 1];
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
                        Print.printError(e.getMessage());
                        errorMessage();
                    }
                    break;
                case "--fasta":
                    fasta = args[i + 1];
                    break;
                case MetaFile.FLAG:
                    try {
                        meta.accept(args[i + 1]);
                    } catch (IllegalArgumentException e) {
                        Print.printError(e.getMessage());
                        errorMessage();
                    }
                    break;
                case "--keep-decoys":
                    keepDecoys = args[i + 1];
                    break;
                //held locally rather than assigned to Constants here: createPredictInputFiles
                //re-reads the parameter file, and a decoyPrefix line in it would overwrite an
                //assignment made now. Forwarded as a command-line override instead, which is applied
                //after the file and wins - the same ordering FragCastPredictor relies on.
                case "--decoy-prefix":
                    decoyTag = args[i + 1];
                    break;
                case "--output-format":
                    outputFormat = args[i + 1];
                    if (outputFormat.equals("parquet") ||
                            outputFormat.equals("mgf") ||
                            outputFormat.equals("librarytsv")) {} else {
                        Print.printError("Unknown output format: " + outputFormat + ". " +
                                "Must be one of mgf, parquet, or librarytsv");
                        errorMessage();
                    }
                    break;
                case "--output-dir":
                    outputDir =  args[i + 1];
                    File directory = new File(outputDir);
                    if (! directory.exists()) {
                        directory.mkdirs();
                    }
                    break;
            }
        }

        if (params.isEmpty() || url.isEmpty() || apiKey.isEmpty() ||
                (fasta.isEmpty() && outputFormat.equals("librarytsv"))) {
            Print.printError("At least one of params, url, model, fasta, or apiKey is missing.");
            errorMessage();
        }
        try {
            mzRange.check(!peptideList.isEmpty());
        } catch (IllegalArgumentException e) {
            Print.printError(e.getMessage());
            System.exit(1);
        }
        //checked here because the peptide list is expanded here, not on the server, which used to check
        if (!peptideList.isEmpty() && (minCharge < 1 || maxCharge < minCharge)) {
            Print.printError("--min-charge must be at least 1 and at most --max-charge; they are " +
                    minCharge + " and " + maxCharge);
            System.exit(1);
        }
        //Read now, whatever the output format, so a meta file that cannot be used stops the run
        //before anything is uploaded. The server is told nothing of it: it predicts the peptides it
        //is given, and the pairs are recorded in the library's Parquet footer, which is where FragDIA
        //reads the enzyme. That footer is written here, by DuckDB, so a parquet library also needs
        //every pair to be one DuckDB can record.
        try {
            meta.read();
            if (outputFormat.equals("parquet")) {
                meta.checkWritable();
            }
        } catch (IllegalArgumentException e) {
            Print.printError(e.getMessage());
            System.exit(1);
        }
        final Map<String, String> footer = meta.footer();
        if (outputFormat.equals("parquet")) {
            printInfo(meta.describe());
        } else if (meta.isSet()) {
            printInfo("A " + outputFormat + " library has no footer: " + MetaFile.FLAG + " is ignored");
        }

        //Every precursor is named in the input: the pin path takes the charges of MSFragger's PSMs, and
        //a peptide list is expanded across minCharge..maxCharge here, so that a precursor outside the
        //m/z range can be left out. The server is therefore told no range of its own: it expands
        //charges only when the input names none.
        File[] inputFiles = PredictUtils.createPredictInputFiles(peptideList, params, keepDecoys, decoyTag,
                minCharge, maxCharge, mzRange);
        minCharge = 0;
        maxCharge = 0;
        if (inputFiles.length == 0) {
            Print.printError(mzRange.leftNothing()
                    ? "No precursor of " + peptideList + " is inside the precursor m/z range " +
                            mzRange.describe() + ", so there is nothing to predict."
                    : "No precursor of " + peptideList + " can be predicted.");
            System.exit(1);
        }
        if (outputDir.isEmpty()) {
            outputDir = inputFiles[0].getParent();
        }

        //prediction
        Print.printInfo("Generating predictions");
        URL uploadUrl = new URL(url + "/predict/upload");
        File modelZip = null;
        if (!model.isEmpty()) {
            modelZip = new File(model);
            if (modelZip.getName().contains("_")) {
                Print.printError(modelZip.getName() + " cannot contain the underscore character. " +
                        "Please replace them with dashes and try again.");
                System.exit(1);
            }
        }

        if (basename.isEmpty()) {
            if (model.isEmpty()) {
                basename = "fragpipe_predict";
            } else {
                String zipName = modelZip.getName();
                int lastIndex = zipName.lastIndexOf(".zip");
                basename = (lastIndex != -1)
                        ? zipName.substring(0, lastIndex)
                        : zipName;
            }
        }

        //verify custom mods exists
        if (!customMods.isEmpty()) {
            if (!Files.exists(Paths.get(customMods))) {
                Print.printError("Custom mods file does not exist");
                System.exit(1);
            }
        }

        //preflight: validate API key before streaming uploads so auth errors surface clearly
        PredictUtils.validateApiKey(url, apiKey);

        EndJob[] endJobs = new EndJob[inputFiles.length];
        String[] jobIds = new String[inputFiles.length];
        for (int i = 0; i < inputFiles.length; i++) {
            FileInputStream customFis = customMods.isEmpty() ? null : new FileInputStream(customMods);
            String jobId = PredictUtils.sendPredRequest(url, uploadUrl, apiKey, inputFiles[i], modelZip,
                    outputFormat, ms2, rt, im, minCharge, maxCharge, customFis, customMods);
            jobIds[i] = jobId;

            //set up shut down hook
            EndJob endJob = new Helpers.EndJob(url + "/predict/cancel/" + jobId);
            Runtime.getRuntime().addShutdownHook(endJob);
            endJobs[i] = endJob;
        }

        //read fasta if needed
        FastaReader fastaReader = new FastaReader(fasta);
        HashMap<String, String> protMap = new HashMap<>();
        if (outputFormat.equals("librarytsv")) {
            Print.printInfo("Reading FASTA file");
            fastaReader.mapProtToGene();

            if (! peptideList.isEmpty()) {
                protMap = mapProteinsListToGenes(peptideList, fastaReader.protToGene);
            } else {
                protMap = mapProteinsListToGenes(inputFiles[0].getAbsolutePath(), fastaReader.protToGene);
            }
        }

        String downloadExtension = "";
        switch (outputFormat) {
            case "librarytsv":
                downloadExtension = ".tsv";
                break;
            case "parquet":
                downloadExtension = ".parquet";
                break;
            case  "mgf":
                downloadExtension = ".mgf";
                break;
            default:
                break;
        }

        //download files and merge
        File totalPredFileInitiator = new File(outputDir + File.separator + basename + downloadExtension);
        if (totalPredFileInitiator.exists()) {
            totalPredFileInitiator.delete();
        }
        File totalPredFileInitiatorParquet = new File(outputDir + File.separator + basename + ".parquet");
        if (totalPredFileInitiatorParquet.exists()) {
            totalPredFileInitiatorParquet.delete();
        }
        String[] subFilePaths = new String[inputFiles.length];

        //initiate total file
        String totalFilePath = outputDir + File.separator + basename + downloadExtension; //only for librarytsv and mgf
        BufferedWriter totalPredFile = null;
        if (outputFormat.equals("mgf")) {
            totalPredFile = new BufferedWriter(new FileWriter(totalFilePath, true));
        }

        boolean verbose = true;
        if (inputFiles.length > 1) {
            verbose = false;
        }
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            for (int i = 0; i < inputFiles.length; i++) {
                String subFilePath = PredictUtils.downloadAndProcess(jobIds[i], url, outputFormat, outputDir,
                        basename + i, protMap, endJobs[i], totalFilePath, conn, verbose);
                subFilePaths[i] = subFilePath;
                Print.printInfo("Downloaded file " + (i + 1) + " of " + inputFiles.length);

                //start merging files together
                if (outputFormat.equals("mgf")) {
                    try (BufferedReader in = new BufferedReader(new FileReader(subFilePath))) {
                        String str;
                        while ((str = in.readLine()) != null) {
                            totalPredFile.write(str + "\n");
                        }
                    } catch (Exception e) {
                        e.printStackTrace();
                        totalPredFile.close();
                        System.exit(1);
                    }
                }

                //delete old file
                if (outputFormat.equals("mgf") || outputFormat.equals("librarytsv")) {
                    File miniFile = new File(subFilePath);
                    miniFile.delete();
                }
            }
            if (outputFormat.equals("mgf")) {
                totalPredFile.close();
            }
        } catch (Exception e) {
            e.printStackTrace();
            if (outputFormat.equals("mgf")) {
                totalPredFile.close();
            }
            System.exit(1);
        }

        if (outputFormat.equals("parquet")) {
            finishParquet(subFilePaths, totalPredFileInitiatorParquet, allowParquetMerging, footer);
        }
        if (outputFormat.equals("mgf") || outputFormat.equals("librarytsv")) {
            Print.printInfo("Total file at " + totalFilePath);
        }

        System.exit(0);
    }

    /**
     * Leave the Parquet chunks the server returned as this run's library, every file of it carrying
     * {@code footer}.
     *
     * <p>One chunk becomes {@code total}. Several are merged into it when {@code merge} is set, and
     * otherwise stay where they are as the library's shards. Whichever it is, each file the run leaves
     * records the meta file's pairs in its footer, in the file's order, since FragDIA reads the
     * enzyme from there and FragPipe requires a library's shards to carry the same footer. The merge
     * writes the footer as it writes the file; a file the server wrote has to be rewritten to get
     * one, which {@link Helpers#writeFooter} skips when there is nothing to record.
     *
     * @param footer the meta file's pairs ({@link MetaFile#footer}); empty for none
     */
    static void finishParquet(String[] subFilePaths, File total, boolean merge, Map<String, String> footer)
            throws IOException, SQLException {
        if (subFilePaths.length > 1) {
            if (merge) {
                Print.printInfo("Merging parquet files"); //TODO: too much RAM and too slow for multiple precursor charges
                                                            //If needed, use Hadoop
                Helpers.mergeParquet(Arrays.asList(subFilePaths), total, footer);

                //delete old files
                for (String subFilePath : subFilePaths) {
                    File subFile = new File(subFilePath);
                    if (subFile.exists()) {
                        subFile.delete();
                    }
                }
            } else {
                for (String subFilePath : subFilePaths) {
                    Helpers.writeFooter(new File(subFilePath), footer);
                }
            }
        } else {
            Files.move(Paths.get(subFilePaths[0]), total.toPath());
            Print.printInfo(subFilePaths[0] + " moved to " + total.getPath());
            Helpers.writeFooter(total, footer);
        }
    }
}
