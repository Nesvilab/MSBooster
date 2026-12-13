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

package modelcallers;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.File;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import allconstants.Constants;
import allconstants.FragCastModels;
import allconstants.FragCastWeights;
import allconstants.LowercaseModelMapper;
import allconstants.ModelCollections;
import bestmodelsearch.ModelCollectionDecider;
import mainsteps.ParameterUtils;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import utils.Model;

// Pins the two contracts that let MSBooster reach FragCast's small/fast Spec model: the model names
// a user may select, and the command line handed to the FragCast executable. Neither test starts a
// process - buildCommand is the seam.
public class FragCastModelCallerTest {


    @BeforeEach
    public void setExecutablePath() {
        Constants.FragCast = "fragcast";
    }

    private String customModsBefore;

    @BeforeEach
    public void saveCustomMods() {
        customModsBefore = Constants.FragCastCustomMods;
    }

    @AfterEach
    public void restoreCustomMods() {
        Constants.FragCastCustomMods = customModsBefore;
    }

    @Test
    public void bothSpecVariantsAreFragCastAndOnlyOneIsFast() {
        assertTrue(FragCastModels.isFragCast(FragCastModels.CONFORMER));
        assertTrue(FragCastModels.isFragCast(FragCastModels.FAST));
        assertFalse(FragCastModels.isFragCast("DIA-NN"));
        assertFalse(FragCastModels.isFragCast("Prosit_2019_intensity"));
        assertFalse(FragCastModels.isFragCast(null));

        assertTrue(FragCastModels.usesFastSpecModel(FragCastModels.FAST));
        assertFalse(FragCastModels.usesFastSpecModel(FragCastModels.CONFORMER));
    }

    // MainClass resolves user-supplied model names through this map and exits when one is missing,
    // so an unmapped name makes the model unselectable however well the rest is wired.
    @Test
    public void theFastModelNameIsSelectableInAnyCasing() {
        HashMap<String, String> mapper = new LowercaseModelMapper().getLowercaseToModel();
        for (String typed : new String[] {"FragCast-Fast", "fragcast-fast", "FRAGCAST-FAST"}) {
            assertEquals(FragCastModels.FAST, mapper.get(typed.toLowerCase()),
                    "not selectable as " + typed);
        }
        assertEquals(FragCastModels.CONFORMER, mapper.get("fragcast"));
    }

    // The fast model is opt-in: it costs a second FragCast run to compare against the Conformer, and
    // RT/IM would be identical, so it is deliberately not a default findBest candidate.
    @Test
    public void theFastModelIsNotADefaultFindBestCandidate() {
        for (List<String> collection : List.of(
                ModelCollections.generalMS2models, ModelCollections.hlaMS2models,
                ModelCollections.timstofMS2models, ModelCollections.generalRTmodels,
                ModelCollections.generalIMmodels)) {
            assertTrue(collection.contains(FragCastModels.CONFORMER));
            assertFalse(collection.contains(FragCastModels.FAST),
                    "the fast model became a default candidate: " + collection);
        }
    }

    // Being absent from the default collections does not put the fast model out of findBest's reach:
    // the *SearchModelsString params resolve names through LowercaseModelMapper, so listing it there
    // makes findBest score it against the Conformer.
    @Test
    public void theFastModelCanBeNamedInTheFindBestSearchList() {
        String saved = ModelCollections.ms2SearchModelsString;
        try {
            ModelCollections.ms2SearchModelsString = "FragCast,fragcast-fast";
            assertEquals(List.of(FragCastModels.CONFORMER, FragCastModels.FAST),
                    ModelCollectionDecider.decideCollection("MS2"));
        } finally {
            ModelCollections.ms2SearchModelsString = saved;
        }
    }

    // One MSBooster job runs FragCast at most once, so both Spec variants cache their library under
    // the same key. Other predictors keep keying on themselves.
    @Test
    public void bothSpecVariantsShareOnePredictionKey() {
        assertEquals(FragCastModels.predictionKey(FragCastModels.CONFORMER),
                FragCastModels.predictionKey(FragCastModels.FAST));
        assertEquals("DIA-NN", FragCastModels.predictionKey("DIA-NN"));
        assertNotEquals(FragCastModels.predictionKey("DIA-NN"),
                FragCastModels.predictionKey(FragCastModels.CONFORMER));
    }

    // Only the MS2 intensities depend on which Spec weights load, so the spectra model chooses them
    // for the whole job and RT/IM follow: the numbers they read are identical either way.
    @Test
    public void theSpectraModelDecidesTheJobsSpecVariant() {
        assertTrue(FragCastModels.jobUsesFastSpecModel(List.of(
                new Model(FragCastModels.FAST, "spectra"),
                new Model(FragCastModels.CONFORMER, "RT"),
                new Model(FragCastModels.CONFORMER, "IM"))));
        assertFalse(FragCastModels.jobUsesFastSpecModel(List.of(
                new Model(FragCastModels.CONFORMER, "spectra"),
                new Model(FragCastModels.FAST, "RT"),
                new Model(FragCastModels.FAST, "IM"))));
    }

    // With no FragCast spectra model the choice cannot change a number, so the first FragCast model
    // named wins - the job never loads weights (FragCast-Spec-Fast.onnx) the user did not ask for.
    @Test
    public void withoutAFragCastSpectraModelTheFirstFragCastModelDecides() {
        assertTrue(FragCastModels.jobUsesFastSpecModel(List.of(
                new Model("Prosit_2020_intensity_HCD", "spectra"),
                new Model(FragCastModels.FAST, "RT"))));
        assertFalse(FragCastModels.jobUsesFastSpecModel(List.of(
                new Model("Prosit_2020_intensity_HCD", "spectra"),
                new Model(FragCastModels.CONFORMER, "RT"),
                new Model(FragCastModels.FAST, "IM"))));
        assertFalse(FragCastModels.jobUsesFastSpecModel(List.of(new Model("DIA-NN", "RT"))));
    }

    @Test
    public void fastAddsTheFlagToTheBuildLibraryCall() {
        List<String> fast = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", true,
                FragCastWeights.base());
        assertEquals(List.of("fragcast", "--task", "build-library", "--fast", "--in", "spectraRT.tsv"),
                fast.subList(0, 6));
        assertTrue(fast.containsAll(List.of("--out", "out.parquet", "--format", "parquet")));
    }

    @Test
    public void theDefaultCallIsUnchangedAndPassesNoFastFlag() {
        List<String> conformer = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                false, FragCastWeights.base());
        assertFalse(conformer.contains("--fast"));
        assertEquals(List.of("fragcast", "--task", "build-library", "--in", "spectraRT.tsv"),
                conformer.subList(0, 5));
        // the fragment-filter flags FragCast's build-library task reads, and their param sources
        assertTrue(conformer.containsAll(List.of("--top-n", "--min-frag-mz", "--min-rel-intensity",
                "--min-frag-size", "--threads")));
        assertEquals(String.valueOf(Constants.fragCastTopN),
                conformer.get(conformer.indexOf("--top-n") + 1));
    }

    // The prefix is on the database token of a protein label, so a library that read the accession
    // alone would write a decoy under its target's identity. FragCast can only keep it if it is told
    // what it is, and it must be the same prefix the rest of the run uses.
    @Test
    public void theDecoyPrefixIsNamedSoDecoysStayDistinguishable() {
        String before = Constants.decoyPrefix;
        try {
            Constants.decoyPrefix = "DECOY_";
            List<String> command = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    false, FragCastWeights.base());
            assertEquals("DECOY_", command.get(command.indexOf("--decoy-prefix") + 1));
        } finally {
            Constants.decoyPrefix = before;
        }
    }

    // FragCast drops rows the input marks is_decoy unless told otherwise. Forwarding keepDecoys is
    // what lets a whole-FASTA peptide list that was digested with its decoys keep them in the
    // library; with keepDecoys = 0 the flag stays off and FragCast leaves them out.
    @Test
    public void keepDecoysIsForwardedToTheBuildLibraryCall() {
        Integer before = Constants.keepDecoys;
        try {
            Constants.keepDecoys = 1;
            assertTrue(FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                    FragCastWeights.base()).contains("--keep-decoys"));
            Constants.keepDecoys = 0;
            assertFalse(FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                    FragCastWeights.base()).contains("--keep-decoys"));
        } finally {
            Constants.keepDecoys = before;
        }
    }

    // A job runs one variant, but findBest scores both against each other and a rerun may switch
    // variants while keeping its predictions; sharing an output path would mix the two libraries up.
    @Test
    public void theTwoVariantsWriteToDifferentFiles() {
        String conformer = FragCastModelCaller.predictionFile("spectraRT.tsv", false,
                FragCastWeights.base());
        String fast = FragCastModelCaller.predictionFile("spectraRT.tsv", true,
                FragCastWeights.base());
        assertEquals("spectraRT.predicted.parquet", conformer);
        assertEquals("spectraRT.fast.predicted.parquet", fast);
        assertNotEquals(conformer, fast);
        // ParquetSpeclibReader is chosen by extension, so both must stay .parquet
        assertTrue(fast.endsWith(".parquet"));
    }

    // Custom weights are what a locally fine-tuned model reaches prediction through. The pretrained
    // case above must stay byte-identical - that is the compatibility pin - so these tests only ever
    // exercise the extra arguments, never the ones that were always there.
    @Test
    public void pretrainedWeightsChangeNeitherTheCommandNorTheFileName() {
        List<String> withBase = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                FragCastWeights.base());
        for (String flag : List.of("--rt-onnx", "--im-onnx", "--spec-onnx")) {
            assertFalse(withBase.contains(flag), "pretrained weights passed " + flag);
        }
        assertEquals("spectraRT.predicted.parquet",
                FragCastModelCaller.predictionFile("spectraRT.tsv", false, FragCastWeights.base()));
    }

    @Test
    public void eachCustomModelAddsExactlyItsOwnFlag() {
        List<String> command = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                FragCastWeights.of("/models/rt.onnx", "", "/models/spec.onnx"));
        assertTrue(command.containsAll(List.of("--rt-onnx", "/models/rt.onnx",
                "--spec-onnx", "/models/spec.onnx")));
        assertFalse(command.contains("--im-onnx"), "an unset property named a weights file");
        // appended after the flags FragCast has always been given, which keep their positions
        assertEquals(List.of("fragcast", "--task", "build-library", "--in", "spectraRT.tsv"),
                command.subList(0, 5));
    }

    // Within one job the fine-tuned pass and the pretrained pass both run FragCast on the same
    // peptide list; sharing an output path would hand the second the first one's library.
    @Test
    public void aFineTunedPassWritesSomewhereElse() {
        String base = FragCastModelCaller.predictionFile("spectraRT.tsv", false, FragCastWeights.base());
        String tuned = FragCastModelCaller.predictionFile("spectraRT.tsv", false,
                FragCastWeights.base().withRt("/models/rt.onnx"));
        assertNotEquals(base, tuned);
        assertTrue(tuned.endsWith(".predicted.parquet"), tuned);
        assertEquals(tuned, FragCastModelCaller.predictionFile("spectraRT.tsv", false,
                FragCastWeights.base().withRt("/models/rt.onnx")), "the file name is not stable");
    }

    // FragCast refuses --fast alongside --spec-onnx: both name the Spec weights. The weights win,
    // because the ONNX declares its own architecture - which is what lets a run predict with a
    // fine-tuned fast model at all.
    @Test
    public void namedMs2WeightsReplaceTheFastFlagRatherThanClashingWithIt() {
        List<String> tuned = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", true,
                FragCastWeights.base().withSpec("/models/FragCast-Spec-Fast.finetuned.onnx"));
        assertFalse(tuned.contains("--fast"), "--fast survived alongside --spec-onnx: " + tuned);
        assertEquals("/models/FragCast-Spec-Fast.finetuned.onnx",
                tuned.get(tuned.indexOf("--spec-onnx") + 1));

        // with no MS2 weights named, --fast is still how the fast model is selected
        assertTrue(FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", true,
                FragCastWeights.base().withRt("/models/rt.onnx")).contains("--fast"));
        assertFalse(FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                FragCastWeights.base().withSpec("/models/spec.onnx")).contains("--fast"));
    }

    // The list names a charge per row, so FragCast predicts exactly those precursors. Passing a
    // range as well would only be reported as overridden, and would matter if a row ever omitted
    // its charge - which MSBooster never does, since the pin always knows it.
    @Test
    public void theCommandLeavesTheChargeToTheList() {
        List<String> command = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                false, FragCastWeights.base());
        assertFalse(command.contains("--min-charge"), "a charge range was passed: " + command);
        assertFalse(command.contains("--max-charge"), "a charge range was passed: " + command);
    }

    // A library prediction is told what to record in its Parquet footer - the --meta file - and is
    // told it after everything the command has always carried, the path untouched. The rescoring
    // command is built by buildCommand alone, which has no way to be given one.
    @Test
    public void aLibraryPredictionAppendsWhatItRecordsAndNothingElseChanges() {
        List<String> recorded = List.of("--meta", "C:\\run #1\\transfer-learning\\fragcast.meta");
        List<String> rescoring = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", true,
                FragCastWeights.base().withRt("/models/rt.onnx"));
        List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv", "out.parquet", true,
                FragCastWeights.base().withRt("/models/rt.onnx"), recorded);

        assertEquals(rescoring, library.subList(0, rescoring.size()));
        assertEquals(recorded, library.subList(rescoring.size(), library.size()));
        assertFalse(rescoring.contains("--meta"), "--meta reached the rescoring command: " + rescoring);
    }

    // Nothing to record is nothing passed: the library command is then the one it always was.
    @Test
    public void aLibraryPredictionWithNothingToRecordIsTheUsualCommand() {
        assertEquals(FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                        FragCastWeights.base()),
                FragCastModelCaller.buildLibraryCommand("spectraRT.tsv", "out.parquet", false,
                        FragCastWeights.base(), List.of()));
    }

    // No license param, no flag: the command is the one it always was, so a FragCast older than
    // --license still runs, and a commercial one looks for its license under its own folder.
    @Test
    public void noLicenseParamPassesNoLicenseFlag() {
        String before = Constants.FragCastLicense;
        try {
            Constants.FragCastLicense = "";
            List<String> rescoring = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    false, FragCastWeights.base());
            List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", false, FragCastWeights.base(), List.of("--meta", "fragcast.meta"));
            assertFalse(rescoring.contains("--license"), "an empty license was passed: " + rescoring);
            assertFalse(library.contains("--license"), "an empty license was passed: " + library);
        } finally {
            Constants.FragCastLicense = before;
        }
    }

    // The license follows every flag the rescoring command already carried, so none of them moves,
    // and the path goes over as one argument however many spaces it holds. The library command is
    // the rescoring one plus what it records, so it carries the license too, with its --meta after.
    @Test
    public void aLicenseIsAppendedLastAndTheLibraryCommandCarriesItToo() {
        String before = Constants.FragCastLicense;
        String license = "C:\\Program Files\\FragPipe\\license-acme.dat";
        try {
            Constants.FragCastLicense = "";
            List<String> unlicensed = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    true, FragCastWeights.base().withRt("/models/rt.onnx"));
            Constants.FragCastLicense = license;
            List<String> rescoring = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    true, FragCastWeights.base().withRt("/models/rt.onnx"));

            assertEquals(unlicensed, rescoring.subList(0, unlicensed.size()));
            assertEquals(List.of("--license", license),
                    rescoring.subList(unlicensed.size(), rescoring.size()));

            List<String> recorded = List.of("--meta", "fragcast.meta");
            List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", true, FragCastWeights.base().withRt("/models/rt.onnx"), recorded);
            assertEquals(rescoring, library.subList(0, rescoring.size()));
            assertEquals(recorded, library.subList(rescoring.size(), library.size()));
        } finally {
            Constants.FragCastLicense = before;
        }
    }

    // The user's library options come after everything MSBooster passes, --license and --meta
    // included, so FragCast - which takes the last value of a repeated flag - lets one override
    // MSBooster's. They are split as the user quoted them.
    @Test
    public void theUsersLibraryOptionsComeLastAfterTheMetaFile() {
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastLibraryCmdOpts;
        try {
            Constants.FragCastLicense = "C:\\Program Files\\FragPipe\\license-acme.dat";
            List<String> recorded = List.of("--meta", "fragcast.meta");
            Constants.FragCastLibraryCmdOpts = "";
            List<String> plain = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", false, FragCastWeights.base(), recorded);
            assertEquals(recorded, plain.subList(plain.size() - 2, plain.size()));

            Constants.FragCastLibraryCmdOpts = "--max-memory 8 --top-n 12 --rt-onnx 'C:\\My models\\RT.onnx'";
            List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", false, FragCastWeights.base(), recorded);
            assertEquals(plain, library.subList(0, plain.size()));
            assertEquals(List.of("--max-memory", "8", "--top-n", "12", "--rt-onnx", "C:\\My models\\RT.onnx"),
                    library.subList(plain.size(), library.size()));

            //blank is nothing: the library command is the one it always was
            Constants.FragCastLibraryCmdOpts = "  ";
            assertEquals(plain, FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", false, FragCastWeights.base(), recorded));
        } finally {
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastLibraryCmdOpts = optsBefore;
        }
    }

    // Rescoring predicts a file nothing outside the run reads, and the options are for the library a
    // user keeps - so neither set of options may change it, the best-model search's quiet runs
    // included, which build the same command.
    @Test
    public void rescoringNeverCarriesTheUsersOptions() {
        String libraryBefore = Constants.FragCastLibraryCmdOpts;
        String fineTuneBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastLibraryCmdOpts = "";
            Constants.FragCastFineTuneCmdOpts = "";
            for (boolean fast : new boolean[] {false, true}) {
                List<String> plain = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                        fast, FragCastWeights.base());
                Constants.FragCastLibraryCmdOpts = "--max-memory 8 --no-im";
                Constants.FragCastFineTuneCmdOpts = "--epochs 5";
                assertEquals(plain, FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                        fast, FragCastWeights.base()));
                Constants.FragCastLibraryCmdOpts = "";
                Constants.FragCastFineTuneCmdOpts = "";
            }
        } finally {
            Constants.FragCastLibraryCmdOpts = libraryBefore;
            Constants.FragCastFineTuneCmdOpts = fineTuneBefore;
        }
    }

    // --- modifications outside UniMod -------------------------------------------------------------

    /**
     * The Custom modifications field of the report that found them missing: a light and a heavy
     * biotin label on cysteine, neither in UniMod, the heavy one written with its deuterium.
     */
    static final String BIOTIN_LABELS = "BiotinTagL@C,C(21)H(33)N(7)O(3)S(1),,463.23657;" +
            "BiotinTagH@C,C(21)H(27)2H(6)N(7)O(3)S(1),,469.27423";

    // FragCast resolves a mass outside UniMod only against the custom mods it is handed and, with
    // 0.11.0 or newer, those the weights it loads carry, and predicts the residue as unmodified
    // without them. They reach it once, as one argument, trimmed and otherwise exactly as written -
    // MSBooster parses none of it - on the command rescoring runs and on the library's, which is the
    // same command with more after it.
    @Test
    public void theCustomModsReachEveryPredictionAsOneArgument() {
        Constants.FragCastCustomMods = "  " + BIOTIN_LABELS + " \t";
        for (boolean fast : new boolean[] {false, true}) {
            List<String> rescoring = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    fast, FragCastWeights.base());
            int mods = rescoring.indexOf("--custom-mods");
            assertTrue(mods > 0, "the custom mods were not passed: " + rescoring);
            assertEquals(mods, rescoring.lastIndexOf("--custom-mods"), rescoring.toString());
            assertEquals(BIOTIN_LABELS, rescoring.get(mods + 1));

            List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", fast, FragCastWeights.base(), List.of("--meta", "fragcast.meta"));
            assertEquals(rescoring, library.subList(0, rescoring.size()));
        }
    }

    // None is nothing: the command is the one it always was, so a FragCast older than the flag still
    // runs, and the tests above that pin that command still describe it.
    @Test
    public void blankCustomModsPassNothing() {
        Constants.FragCastCustomMods = "";
        List<String> plain = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                FragCastWeights.base().withRt("/models/rt.onnx"));
        assertFalse(plain.contains("--custom-mods"), "an empty value was passed: " + plain);
        for (String blank : new String[] {" ", " \t ", null}) {
            Constants.FragCastCustomMods = blank;
            assertEquals(plain, FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet", false,
                    FragCastWeights.base().withRt("/models/rt.onnx")), "[" + blank + "]");
        }
    }

    // The custom mods are MSBooster's parameter: they follow every flag FragCast has always been
    // given and precede the weights, the license and what the library records. The user's library
    // options still come last of all, so a --custom-mods of their own is the one FragCast keeps.
    @Test
    public void theCustomModsFollowMsboostersFlagsAndPrecedeTheUsersOptions() {
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastLibraryCmdOpts;
        Integer keepDecoysBefore = Constants.keepDecoys;
        try {
            Constants.FragCastLicense = "license.dat";
            Constants.keepDecoys = 1;
            Constants.FragCastCustomMods = BIOTIN_LABELS;
            Constants.FragCastLibraryCmdOpts = "--custom-mods Mine@K,C(1),,12.0";
            List<String> library = FragCastModelCaller.buildLibraryCommand("spectraRT.tsv",
                    "out.parquet", false, FragCastWeights.base().withRt("/models/rt.onnx"),
                    List.of("--meta", "fragcast.meta"));

            int mods = library.indexOf("--custom-mods");
            assertEquals(BIOTIN_LABELS, library.get(mods + 1));
            assertTrue(library.indexOf("--decoy-prefix") < mods && library.indexOf("--keep-decoys") < mods,
                    library.toString());
            assertTrue(mods < library.indexOf("--rt-onnx") && mods < library.indexOf("--license")
                    && mods < library.indexOf("--meta"), library.toString());
            assertEquals(List.of("--custom-mods", "Mine@K,C(1),,12.0"),
                    library.subList(library.size() - 2, library.size()));
        } finally {
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastLibraryCmdOpts = optsBefore;
            Constants.keepDecoys = keepDecoysBefore;
        }
    }

    // A rescoring run has no --custom-mods flag of its own: a FragCastCustomMods line of its
    // parameter file is how it is given them, and that line, read the way every run reads it, is
    // what the rescoring command hands FragCast.
    @Test
    public void aRescoringRunTakesTheCustomModsFromItsParameterFile(@TempDir Path dir) throws Exception {
        Map<Field, Object> before = new HashMap<>();
        for (Field f : Constants.class.getFields()) {
            if (!Modifier.isFinal(f.getModifiers()) && Modifier.isStatic(f.getModifiers())) {
                before.put(f, f.get(null));
            }
        }
        try {
            File params = dir.resolve("params.txt").toFile();
            Files.write(params.toPath(), ("FragCast = fragcast\nFragCastCustomMods = " + BIOTIN_LABELS +
                    "\n").getBytes(StandardCharsets.UTF_8));
            HashMap<String, String> map = new HashMap<>();
            ParameterUtils.processCommandLineInputs(new String[] {"--paramsList", params.getPath(),
                    "--requirePinMzml", "false"}, map);
            ParameterUtils.updateConstants(map);

            assertEquals(BIOTIN_LABELS, Constants.FragCastCustomMods);
            List<String> rescoring = FragCastModelCaller.buildCommand("spectraRT.tsv", "out.parquet",
                    false, FragCastWeights.base());
            assertEquals(BIOTIN_LABELS, rescoring.get(rescoring.indexOf("--custom-mods") + 1));
        } finally {
            for (Map.Entry<Field, Object> e : before.entrySet()) {
                e.getKey().set(null, e.getValue());
            }
        }
    }

    // A failed rescoring prediction ends the run with one line: the code, the command to run by hand,
    // and what the code means when that is known. The command is printed nowhere else.
    @Test
    public void aFailedPredictionIsOneLineWithTheCommand() {
        List<String> command = List.of("fragcast", "--task", "build-library", "--in", "spectraRT.tsv");

        assertEquals("FragCast exited with code 42: fragcast --task build-library --in spectraRT.tsv",
                FragCastModelCaller.failure(new FragCastProcess.Result(42, List.of("something went wrong")),
                        command));

        String killed = FragCastModelCaller.failure(new FragCastProcess.Result(137, List.of()), command);
        assertTrue(killed.startsWith("FragCast exited with code 137: fragcast --task build-library "
                + "--in spectraRT.tsv - "), killed);
        assertTrue(killed.contains("memory"), killed);
        assertFalse(killed.contains("\n"), killed);
    }
}
