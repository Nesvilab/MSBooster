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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.File;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import allconstants.Constants;
import allconstants.FragCastWeights;
import mainsteps.ParameterUtils;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

// Two contracts, neither of which starts a process: the command line FragCast is handed for a
// fine-tune, and the reading of what it prints back. The log fixtures below are verbatim output
// from a real FragCast run, so a change to its message format fails here rather than in the field,
// where an unparsed export line would silently mean "this run produced nothing to predict with".
public class FragCastFineTuneCallerTest {
    private static final File TRAIN = new File("train.tsv");
    private static final File SAVE = new File("out.onnx");

    @BeforeEach
    public void setUp() {
        Constants.FragCast = "fragcast";
        Constants.numThreads = 8;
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

    private static List<String> argv(String task, String baseOnnx) {
        return FragCastFineTuneCaller.buildCommand(
                FragCastFineTuneJob.forTask(task, TRAIN, baseOnnx, SAVE));
    }

    @Test
    public void everyTaskTrainsAndExports() {
        for (String task : FragCastWeights.TASKS) {
            List<String> command = argv(task, "/models/x.onnx");
            assertEquals(Arrays.asList("fragcast", "--task", task), command.subList(0, 3), task);
            assertTrue(command.containsAll(Arrays.asList("--train", TRAIN.getAbsolutePath(),
                    "--save-onnx", SAVE.getAbsolutePath())), task);
        }
    }

    // MSBooster never adds any of these itself; FragCastFineTuneCaller says why for each. A user may
    // still name one in FragCastFineTuneCmdOpts, which these commands leave empty.
    @Test
    public void flagsMsboosterLeavesOutAreNeverPassed() {
        for (String task : FragCastWeights.TASKS) {
            List<String> command = argv(task, "/models/x.onnx");
            for (String flag : new String[] {"--fast", "--lora", "--grid", "--extra-blocks", "--ce"}) {
                assertFalse(command.contains(flag), task + " passed " + flag + ": " + command);
            }
        }
    }

    // FragCast derives the ion-mobility default from the retention-time path by string
    // substitution, so the weights are always named outright.
    @Test
    public void weightsAreNamedExplicitlyWhenTheyCanBeLocated() {
        List<String> command = argv("im", "/models/FragCast-IM.onnx");
        int i = command.indexOf("--onnx");
        assertTrue(i >= 0, "--onnx was omitted: " + command);
        assertEquals("/models/FragCast-IM.onnx", command.get(i + 1));

        //with nowhere to point, FragCast resolves its own bundled file rather than being handed a guess
        assertFalse(argv("im", "").contains("--onnx"));
    }

    // One library is all FragCast needs: it holds out its own --val-frac slice of --train to select
    // the best epoch against. Naming --val-frac here - and this once named it as 0, to reclaim the
    // rows for training - would leave it nothing to select on.
    @Test
    public void noevalLibraryAndNoHoldoutFractionArePassed() {
        for (String task : FragCastWeights.TASKS) {
            List<String> command = argv(task, "/models/x.onnx");
            assertFalse(command.contains("--eval"), task + " passed --eval: " + command);
            assertFalse(command.contains("--val-frac"), task + " pinned --val-frac: " + command);
        }
    }

    // Every hyperparameter belongs to FragCast. Pinning one here would freeze it at whatever was
    // true when this integration was written, and each model's tuned value moves with the executable.
    @Test
    public void nohyperparameterIsNamedOnTheCommandLine() {
        for (String task : FragCastWeights.TASKS) {
            List<String> command = argv(task, "/models/x.onnx");
            for (String flag : new String[] {"--topk", "--epochs", "--batch", "--lr", "--wd",
                    "--warmup", "--seed", "--train-blocks", "--optimizer", "--patience"}) {
                assertFalse(command.contains(flag),
                        task + " named the hyperparameter " + flag + ": " + command);
            }
        }
    }

    // Both MS2 models are fine-tunable; --fast is never passed, because FragCast refuses it
    // alongside --onnx and reads the architecture out of the weights file instead. Naming the fast
    // weights is therefore the whole of what makes a fine-tune a fast one.
    @Test
    public void thefastMs2ModelIsFineTunedByNamingItsWeights() {
        assertEquals("FragCast-Spec-Fast.onnx", FragCastFineTuneJob.weightsFileName("spec", true));
        assertEquals("FragCast-Spec.onnx", FragCastFineTuneJob.weightsFileName("spec", false));
        //the other two tasks have one model each, whichever Spec model the job predicts with
        for (boolean fast : new boolean[] {true, false}) {
            assertEquals("FragCast-RT.onnx", FragCastFineTuneJob.weightsFileName("rt", fast));
            assertEquals("FragCast-IM.onnx", FragCastFineTuneJob.weightsFileName("im", fast));
        }
        List<String> command = argv("spec", "/models/FragCast-Spec-Fast.onnx");
        assertFalse(command.contains("--fast"), "--fast was passed alongside --onnx: " + command);
        assertEquals("/models/FragCast-Spec-Fast.onnx", command.get(command.indexOf("--onnx") + 1));
    }

    // What MSBooster does still name is what only it knows.
    @Test
    public void whatMsboosterKnowsIsStillNamed() {
        List<String> command = argv("rt", "/models/x.onnx");
        assertEquals("8", command.get(command.indexOf("--threads") + 1),
                "the thread budget was left to FragCast: " + command);
        assertTrue(command.contains("--save-onnx"), command.toString());
    }

    // A commercial FragCast checks its license on every call, fine-tunes included. The license is
    // named after every flag MSBooster has always passed (only FragCastFineTuneCmdOpts follows it,
    // empty here) and only when there is one, so with none every task's command is the one it was.
    @Test
    public void everyTaskIsHandedTheLicenseLastAndOnlyWhenOneIsNamed() {
        String before = Constants.FragCastLicense;
        String license = "C:\\Program Files\\FragPipe\\license-acme.dat";
        try {
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastLicense = "";
                List<String> unlicensed = argv(task, "/models/x.onnx");
                assertFalse(unlicensed.contains("--license"),
                        task + " passed an empty license: " + unlicensed);

                Constants.FragCastLicense = license;
                List<String> licensed = argv(task, "/models/x.onnx");
                assertEquals(unlicensed, licensed.subList(0, unlicensed.size()), task);
                assertEquals(Arrays.asList("--license", license),
                        licensed.subList(unlicensed.size(), licensed.size()), task);
            }
        } finally {
            Constants.FragCastLicense = before;
        }
    }

    // The user's options follow everything MSBooster names, the license included, because FragCast
    // takes the last value of a repeated flag: that is what lets one override MSBooster's. Every task
    // is handed the same ones, split as the user quoted them.
    @Test
    public void theUsersOptionsComeLastOnEveryTaskAfterTheLicense() {
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        String license = "C:\\Program Files\\FragPipe\\license-acme.dat";
        try {
            Constants.FragCastLicense = license;
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastFineTuneCmdOpts = "";
                List<String> plain = argv(task, "/models/x.onnx");
                assertEquals(Arrays.asList("--license", license),
                        plain.subList(plain.size() - 2, plain.size()), task);

                Constants.FragCastFineTuneCmdOpts =
                        "--epochs 20 --threads 2 --eval \"C:\\My data\\eval.tsv\"";
                List<String> withOpts = argv(task, "/models/x.onnx");
                assertEquals(plain, withOpts.subList(0, plain.size()), task);
                assertEquals(Arrays.asList("--epochs", "20", "--threads", "2", "--eval",
                                "C:\\My data\\eval.tsv"),
                        withOpts.subList(plain.size(), withOpts.size()), task);
            }
        } finally {
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // An empty or blank param is no options at all, so every task's command is the one it was - and
    // the tests above, which pin that command, still describe it.
    @Test
    public void aBlankOptionsParamLeavesEveryTaskAsItWas() {
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastLicense = "";
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastFineTuneCmdOpts = "";
                List<String> empty = argv(task, "/models/x.onnx");
                assertEquals(Arrays.asList("--threads", "8", "--decoy-prefix", Constants.decoyPrefix),
                        empty.subList(empty.size() - 4, empty.size()),
                        task + " gained arguments from an empty param: " + empty);
                Constants.FragCastFineTuneCmdOpts = " \t ";
                assertEquals(empty, argv(task, "/models/x.onnx"), task);
            }
        } finally {
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // The two training-library filters are off by default, and each flag is passed only when its
    // parameter asks for it, to every task alike.
    @Test
    public void theTrainingFiltersArePassedOnlyWhenAskedFor() {
        Boolean excludeBefore = Constants.FragCastExcludeInSourceFragments;
        Double probBefore = Constants.FragCastMinSiteProb;
        try {
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastExcludeInSourceFragments = false;
                Constants.FragCastMinSiteProb = 0.0;
                List<String> plain = argv(task, "/models/x.onnx");
                assertFalse(plain.contains("--exclude-in-source-fragments"), task + ": " + plain);
                assertFalse(plain.contains("--min-site-prob"), task + ": " + plain);

                Constants.FragCastExcludeInSourceFragments = true;
                assertEquals(List.of("--exclude-in-source-fragments"),
                        FragCastFineTuneCaller.trainingFilterOpts());
                Constants.FragCastMinSiteProb = 0.75;
                assertEquals(List.of("--exclude-in-source-fragments", "--min-site-prob", "0.75"),
                        FragCastFineTuneCaller.trainingFilterOpts());
                Constants.FragCastExcludeInSourceFragments = false;
                assertEquals(List.of("--min-site-prob", "0.75"),
                        FragCastFineTuneCaller.trainingFilterOpts());
                List<String> filtered = argv(task, "/models/x.onnx");
                assertEquals("0.75", filtered.get(filtered.indexOf("--min-site-prob") + 1), task);
                Constants.FragCastMinSiteProb = 1.0;
                assertEquals(List.of("--min-site-prob", "1.0"), FragCastFineTuneCaller.trainingFilterOpts());
            }
        } finally {
            Constants.FragCastExcludeInSourceFragments = excludeBefore;
            Constants.FragCastMinSiteProb = probBefore;
        }
    }

    // The filters are MSBooster's parameters, so they go after everything else MSBooster names but
    // before the license and the user's options: those stay last, and FragCast's last-value-wins
    // parsing lets a user's --min-site-prob override the parameter's.
    @Test
    public void theTrainingFiltersComeBeforeTheLicenseAndTheUsersOptions() {
        Boolean excludeBefore = Constants.FragCastExcludeInSourceFragments;
        Double probBefore = Constants.FragCastMinSiteProb;
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastExcludeInSourceFragments = true;
            Constants.FragCastMinSiteProb = 0.75;
            Constants.FragCastLicense = "license.dat";
            Constants.FragCastFineTuneCmdOpts = "--epochs 5 --min-site-prob 0.9";
            for (String task : FragCastWeights.TASKS) {
                List<String> command = argv(task, "/models/x.onnx");
                int threads = command.indexOf("--threads");
                int exclude = command.indexOf("--exclude-in-source-fragments");
                int prob = command.indexOf("--min-site-prob");
                int license = command.indexOf("--license");
                assertTrue(threads < exclude && exclude < prob && prob < license, task + ": " + command);
                assertEquals(Arrays.asList("--license", "license.dat", "--epochs", "5",
                                "--min-site-prob", "0.9"),
                        command.subList(license, command.size()), task);
            }
        } finally {
            Constants.FragCastExcludeInSourceFragments = excludeBefore;
            Constants.FragCastMinSiteProb = probBefore;
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // A failed task stops the run only when the user's own options may be its cause. The filters
    // are not the user's options, so with them alone a failed task still costs only that task.
    @Test
    public void theTrainingFiltersAreNotTheUsersOptions() {
        Boolean excludeBefore = Constants.FragCastExcludeInSourceFragments;
        Double probBefore = Constants.FragCastMinSiteProb;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastExcludeInSourceFragments = true;
            Constants.FragCastMinSiteProb = 0.75;
            Constants.FragCastFineTuneCmdOpts = "";
            assertFalse(FragCastFineTuneCaller.hasCmdOpts());
            assertTrue(FragCastFineTuneCaller.cmdOpts().isEmpty());
        } finally {
            Constants.FragCastExcludeInSourceFragments = excludeBefore;
            Constants.FragCastMinSiteProb = probBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // FragCast refuses a threshold outside [0, 1] on every task, so it is refused here, naming the
    // parameter, before any task runs.
    @Test
    public void aThresholdOutsideZeroToOneIsRefused() {
        Double probBefore = Constants.FragCastMinSiteProb;
        try {
            for (Double p : new Double[] {-0.1, 1.5, Double.NaN, null}) {
                Constants.FragCastMinSiteProb = p;
                IllegalArgumentException e = assertThrows(IllegalArgumentException.class,
                        FragCastFineTuneCaller::trainingFilterOpts, String.valueOf(p));
                assertTrue(e.getMessage().startsWith("FragCastMinSiteProb must be within [0, 1]"),
                        e.getMessage());
            }
        } finally {
            Constants.FragCastMinSiteProb = probBefore;
        }
    }

    // The library options are for the library a prediction keeps; a fine-tune never sees them.
    @Test
    public void theLibraryOptionsNeverReachAFineTune() {
        String before = Constants.FragCastLibraryCmdOpts;
        try {
            Constants.FragCastLibraryCmdOpts = "";
            List<String> plain = argv("spec", "/models/x.onnx");
            Constants.FragCastLibraryCmdOpts = "--max-memory 8 --no-im";
            assertEquals(plain, argv("spec", "/models/x.onnx"));
        } finally {
            Constants.FragCastLibraryCmdOpts = before;
        }
    }

    // FragCast leaves decoys out of every fine-tune, but by its own rev_ unless told otherwise, so a
    // search with another tag would train on its decoys. Every task is handed the search's tag, once,
    // after the thread count and before the filters, the license and the user's options; a user's
    // own --decoy-prefix still comes last and wins. It is MSBooster's, not an option of the user's.
    @Test
    public void everyTaskIsHandedTheSearchsDecoyTag() {
        String decoyBefore = Constants.decoyPrefix;
        Boolean excludeBefore = Constants.FragCastExcludeInSourceFragments;
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.decoyPrefix = "DECOY_";
            Constants.FragCastExcludeInSourceFragments = true;
            Constants.FragCastLicense = "license.dat";
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastFineTuneCmdOpts = "";
                assertFalse(FragCastFineTuneCaller.hasCmdOpts());
                List<String> command = argv(task, "/models/x.onnx");
                int decoy = command.indexOf("--decoy-prefix");
                assertEquals(decoy, command.lastIndexOf("--decoy-prefix"), task + ": " + command);
                assertEquals("DECOY_", command.get(decoy + 1), task);
                assertTrue(command.indexOf("--threads") < decoy
                        && decoy < command.indexOf("--exclude-in-source-fragments")
                        && decoy < command.indexOf("--license"), task + ": " + command);

                Constants.FragCastFineTuneCmdOpts = "--decoy-prefix XXX_";
                List<String> overridden = argv(task, "/models/x.onnx");
                assertEquals(Arrays.asList("--decoy-prefix", "XXX_"),
                        overridden.subList(overridden.size() - 2, overridden.size()), task);
            }
        } finally {
            Constants.decoyPrefix = decoyBefore;
            Constants.FragCastExcludeInSourceFragments = excludeBefore;
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // An empty tag is named too, as an empty argument: FragCast reads it as "no decoy check", where
    // leaving the flag out would have it leave out the rev_ entries of a search that names no tag.
    @Test
    public void anEmptyDecoyTagIsNamedRatherThanLeftToFragCastsDefault() {
        String before = Constants.decoyPrefix;
        try {
            Constants.decoyPrefix = "";
            for (String task : FragCastWeights.TASKS) {
                List<String> command = argv(task, "/models/x.onnx");
                int decoy = command.indexOf("--decoy-prefix");
                assertTrue(decoy >= 0, task + " left the decoy tag to FragCast: " + command);
                assertEquals("", command.get(decoy + 1), task);
            }
        } finally {
            Constants.decoyPrefix = before;
        }
    }

    // FragPipe hands a local fine-tune its decoy tag as a decoyPrefix line of the parameter file.
    // Read the way FragCastLocalWorkflow.fineTuneOnLibrary reads it, that line is what every task is
    // handed, an empty value included.
    @Test
    public void theParameterFilesDecoyPrefixReachesEveryTask(@TempDir Path dir) throws Exception {
        Map<Field, Object> before = new HashMap<>();
        for (Field f : Constants.class.getFields()) {
            if (!Modifier.isFinal(f.getModifiers()) && Modifier.isStatic(f.getModifiers())) {
                before.put(f, f.get(null));
            }
        }
        try {
            for (String tag : new String[] {"DECOY_", ""}) {
                File params = dir.resolve("params.txt").toFile();
                Files.write(params.toPath(), ("FragCast = fragcast\nnumThreads = 8\ndecoyPrefix = " +
                        tag + "\n").getBytes(StandardCharsets.UTF_8));
                HashMap<String, String> map = new HashMap<>();
                ParameterUtils.processCommandLineInputs(new String[] {"--paramsList",
                        params.getPath(), "--requirePinMzml", "false"}, map);
                ParameterUtils.updateConstants(map);
                assertEquals(tag, Constants.decoyPrefix);
                for (String task : FragCastWeights.TASKS) {
                    List<String> command = argv(task, "/models/x.onnx");
                    assertEquals(tag, command.get(command.indexOf("--decoy-prefix") + 1),
                            "[" + tag + "] " + task);
                }
            }
        } finally {
            for (Map.Entry<Field, Object> e : before.entrySet()) {
                e.getKey().set(null, e.getValue());
            }
        }
    }

    // A training precursor carrying a mass FragCast cannot resolve is left out of the task, so a label
    // outside UniMod is learned only when FragCast is handed its composition. Every task is handed the
    // parameter once, trimmed and otherwise as written, after the training filters and before the
    // license and the user's options - so a --custom-mods of the user's own is the one FragCast keeps.
    @Test
    public void everyTaskIsHandedTheCustomModsBeforeTheLicenseAndTheUsersOptions() {
        Boolean excludeBefore = Constants.FragCastExcludeInSourceFragments;
        String licenseBefore = Constants.FragCastLicense;
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastExcludeInSourceFragments = true;
            Constants.FragCastLicense = "license.dat";
            Constants.FragCastCustomMods = " " + FragCastModelCallerTest.BIOTIN_LABELS + "\t";
            for (String task : FragCastWeights.TASKS) {
                Constants.FragCastFineTuneCmdOpts = "";
                List<String> command = argv(task, "/models/x.onnx");
                int mods = command.indexOf("--custom-mods");
                assertTrue(mods > 0, task + " was not handed the custom mods: " + command);
                assertEquals(mods, command.lastIndexOf("--custom-mods"), task + ": " + command);
                assertEquals(FragCastModelCallerTest.BIOTIN_LABELS, command.get(mods + 1), task);
                assertTrue(command.indexOf("--decoy-prefix") < mods
                        && command.indexOf("--exclude-in-source-fragments") < mods
                        && mods < command.indexOf("--license"), task + ": " + command);

                Constants.FragCastFineTuneCmdOpts = "--custom-mods Mine@K,C(1),,12.0";
                List<String> overridden = argv(task, "/models/x.onnx");
                assertEquals(Arrays.asList("--custom-mods", "Mine@K,C(1),,12.0"),
                        overridden.subList(overridden.size() - 2, overridden.size()), task);
            }
        } finally {
            Constants.FragCastExcludeInSourceFragments = excludeBefore;
            Constants.FragCastLicense = licenseBefore;
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    // None is nothing, on every task: the command is the one it always was.
    @Test
    public void blankCustomModsLeaveEveryTaskAsItWas() {
        for (String task : FragCastWeights.TASKS) {
            Constants.FragCastCustomMods = "";
            List<String> plain = argv(task, "/models/x.onnx");
            assertFalse(plain.contains("--custom-mods"), task + " passed an empty value: " + plain);
            for (String blank : new String[] {" ", " \t ", null}) {
                Constants.FragCastCustomMods = blank;
                assertEquals(plain, argv(task, "/models/x.onnx"), task + " [" + blank + "]");
            }
        }
    }

    // The custom mods are MSBooster's parameter rather than options of the user's, as the filters
    // are: a failed task with them set still costs only that task - unless what failed was FragCast
    // refusing them, which every task would repeat (see FragCastTransferLearnerTest).
    @Test
    public void theCustomModsAreNotTheUsersOptions() {
        String optsBefore = Constants.FragCastFineTuneCmdOpts;
        try {
            Constants.FragCastCustomMods = FragCastModelCallerTest.BIOTIN_LABELS;
            Constants.FragCastFineTuneCmdOpts = "";
            assertFalse(FragCastFineTuneCaller.hasCmdOpts());
            assertTrue(FragCastFineTuneCaller.cmdOpts().isEmpty());
        } finally {
            Constants.FragCastFineTuneCmdOpts = optsBefore;
        }
    }

    private static final List<String> RT_LOG = Arrays.asList(
            "[2026-08-18 14:39:49 INFO] Fine-tune: task=rt params=334337 base=FragCast-RT.onnx",
            "[2026-08-18 14:39:49 INFO] No --eval given: holding out 10% of --train (303 precursors) for model selection",
            "[2026-08-18 14:39:49 INFO] Loaded train n=2697 (0.16s), eval n=303",
            "[2026-08-18 14:39:49 INFO] Baseline: Pearson=0.7800 MAE=34.688s",
            "[2026-08-18 14:39:58 INFO] Fine-tuned: Pearson=0.9200 Spearman=0.9100 MAE=12.400s RMSE=18.100s",
            "[2026-08-18 14:39:58 INFO] Wrote fine-tuned model (de-normalized to physical units, "
                    + "mu=49.4343 sd=40.0534) -> out.onnx");

    private static final List<String> SPEC_LOG = Arrays.asList(
            "[2026-08-18 14:40:26 INFO] Spec: train precursors=2684 eval precursors=302 (read 0.3s)",
            "[2026-08-18 14:40:26 INFO] Spec baseline: cosine=0.3381 spectral_angle=0.2235 (eval 0.7s, 451 prec/s)",
            "[2026-08-18 14:41:14 INFO] Spec fine-tuned: cosine=0.4083 spectral_angle=0.2724",
            "[2026-08-18 14:41:14 INFO] Wrote fine-tuned model -> out.onnx");

    @Test
    public void aRegressionRunIsReadOutOfItsLog() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, TRAIN, RT_LOG);
        assertEquals(2697, outcome.trainCount);
        assertEquals(303, outcome.evalCount);
        assertEquals(0.78, outcome.baselineMetric, 1e-9);
        assertEquals(0.92, outcome.finalMetric, 1e-9);
        assertEquals(34.688, outcome.baselineMae, 1e-9);
        assertEquals(12.4, outcome.finalMae, 1e-9);
        assertEquals("s", outcome.maeUnit);
        assertEquals(49.4343, outcome.labelMean, 1e-9);
        assertEquals(40.0534, outcome.labelSd, 1e-9);
        assertTrue(outcome.exported);
        assertEquals("Pearson", outcome.metricName());
    }

    // The ion-mobility unit is appended to the error with no separator ("MAE=0.1491/K0"), which a
    // less careful pattern reads as 0.14910.
    @Test
    public void theIonMobilityUnitDoesNotBleedIntoTheError() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("im", 0, TRAIN, Arrays.asList(
                "[2026-08-18 14:40:04 INFO] Loaded train n=2697 (0.19s), eval n=303",
                "[2026-08-18 14:40:04 INFO] Baseline: Pearson=0.8272 MAE=0.1491/K0",
                "[2026-08-18 14:40:13 INFO] Fine-tuned: Pearson=0.8694 Spearman=0.8600 "
                        + "MAE=0.1201/K0 RMSE=0.1731/K0"));
        assertEquals(0.8272, outcome.baselineMetric, 1e-9);
        assertEquals(0.8694, outcome.finalMetric, 1e-9);
        //FragCast prints the error to three decimals and then appends "1/K0" with no separator,
        //so the true values are 0.149 and 0.120 - reading 0.1491 would be reading the unit
        assertEquals(0.149, outcome.baselineMae, 1e-9);
        assertEquals(0.120, outcome.finalMae, 1e-9);
        assertEquals("1/K0", outcome.maeUnit, "the unit was read as part of the number");
        assertEquals("im: train=2697 eval=303 Pearson 0.8272 -> 0.8694 MAE 0.149 -> 0.120 1/K0",
                outcome.summary());
    }

    // The MS2 task labels its lines differently and reports cosine rather than correlation.
    @Test
    public void anMs2RunIsReadOutOfItsDifferentlyLabelledLog() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("spec", 0, TRAIN, SPEC_LOG);
        assertEquals(2684, outcome.trainCount);
        assertEquals(302, outcome.evalCount);
        assertEquals(0.3381, outcome.baselineMetric, 1e-9);
        assertEquals(0.4083, outcome.finalMetric, 1e-9);
        assertTrue(outcome.exported);
        assertEquals("cosine", outcome.metricName());
        assertEquals("spec: train=2684 eval=302 cosine 0.3381 -> 0.4083", outcome.summary(),
                "MS2 reports no error, so the summary must not claim one");
    }

    // The fast MS2 model labels its lines "Spec[FAST]" and calls its export a "FAST model". Reading
    // that export as none dropped every fast fine-tune, and with FragCastFineTuneCmdOpts set it
    // would stop the run over a model that was written.
    @Test
    public void aFastMs2RunIsReadOutOfItsOwnLog() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("spec", 0, existingFile(),
                Arrays.asList(
                        "[2026-11-22 21:21:34 INFO] Spec[FAST cnn_bigru]: base=FragCast-Spec-Fast.onnx d=96 trainable=149574 of 251910 params (BiGRU+prepare+post+head)",
                        "[2026-11-22 21:21:34 INFO] No --eval given: holding out 10% of --train (1 precursors) for model selection",
                        "[2026-11-22 21:21:34 INFO] Spec[FAST]: train precursors=11 eval precursors=1",
                        "[2026-11-22 21:21:34 INFO]   fast-ft epoch  0  lr=3.00e-6  val_cos=0.9514  BEST",
                        "[2026-11-22 21:21:34 INFO]   fast-ft epoch  1  lr=6.00e-6  val_cos=0.9540  BEST",
                        "[2026-11-22 21:21:34 INFO] Best validation cosine: 0.9540 at epoch 1",
                        "[2026-11-22 21:21:34 INFO] Spec[FAST] cosine: 0.9501 -> 0.9540  (0.1s)",
                        "[2026-11-22 21:21:34 INFO] Wrote fine-tuned FAST model -> out.onnx"));
        assertTrue(outcome.exported, "the fast export line was not read");
        assertNull(outcome.unusableReason(), "a fast fine-tune that wrote its weights was refused");
        assertEquals("spec: train=11 eval=1 cosine 0.9501 -> 0.9540", outcome.summary());
    }

    @Test
    public void aGenuineImprovementIsUsable() {
        FragCastFineTuneOutcome rt = FragCastFineTuneOutcome.parse("rt", 0, existingFile(), RT_LOG);
        assertNull(rt.unusableReason(), "a real improvement was refused");
        FragCastFineTuneOutcome spec = FragCastFineTuneOutcome.parse("spec", 0, existingFile(), SPEC_LOG);
        assertNull(spec.unusableReason());
    }

    // Correlation is scale-invariant, so it can improve while the predictions drift away from the
    // measurements. The error is still read and still printed - that is the whole reason to print
    // it - but a model the user asked for and FragCast wrote is a model MSBooster predicts with;
    // how good it is, is not MSBooster's call.
    @Test
    public void abetterCorrelationWithAworseErrorIsStillUsed() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(), Arrays.asList(
                "[t INFO] Loaded train n=2697 (0.16s), eval n=303",
                "[t INFO] Baseline: Pearson=-0.1391 MAE=29.450s",
                "[t INFO] Fine-tuned: Pearson=-0.1008 Spearman=-0.1000 MAE=29.865s RMSE=30.000s",
                "[t INFO] Wrote fine-tuned model (de-normalized to physical units, mu=1.0 sd=1.0) -> out.onnx"));
        assertNull(outcome.unusableReason(), "a written model was refused over its error");
        //the numbers are still parsed and still reported: they are the run log, not a verdict
        assertEquals(29.450, outcome.baselineMae, 1e-9);
        assertEquals(29.865, outcome.finalMae, 1e-9);
        assertTrue(outcome.summary().endsWith("MAE 29.450 -> 29.865 s"),
                "the worsening error was left out of the summary: " + outcome.summary());
    }

    // FragCast selects the best epoch against its own holdout. If what it exports still scores below
    // the baseline, that is its judgement and the user's to read, not a reason to discard the file.
    @Test
    public void amodelWhoseMetricFellIsStillUsed() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("spec", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Spec: train precursors=2684 eval precursors=302 (read 0.3s)",
                        "[t INFO] Spec baseline: cosine=0.4083 spectral_angle=0.2724 (eval 0.7s, 451 prec/s)",
                        "[t INFO] Spec fine-tuned: cosine=0.3381 spectral_angle=0.2235",
                        "[t INFO] Wrote fine-tuned model -> out.onnx"));
        assertTrue(outcome.finalMetric < outcome.baselineMetric, "the fixture no longer falls");
        assertNull(outcome.unusableReason(), "a model was refused for scoring below its baseline");
    }

    // The test above covers spec, the one task whose export states no scale and so never reaches the
    // mu/sd check. Retention time and ion mobility do reach it, so they need their own fixture: a
    // fallen metric alongside a sound standardization must still be used, or the check that survives
    // to guard the scale quietly becomes the merit gate that was removed.
    @Test
    public void anrtModelWhoseMetricFellIsStillUsedWhenItsScaleIsSound() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Loaded train n=2697 (0.16s), eval n=303",
                        "[t INFO] Baseline: Pearson=0.9200 MAE=12.400s",
                        "[t INFO] Fine-tuned: Pearson=0.7800 Spearman=0.7700 MAE=34.688s RMSE=40.100s",
                        "[t INFO] Wrote fine-tuned model (de-normalized to physical units, "
                                + "mu=49.4343 sd=40.0534) -> out.onnx"));
        assertTrue(outcome.denormalizedExport, "the fixture no longer reaches the mu/sd check");
        assertTrue(outcome.finalMetric < outcome.baselineMetric, "the fixture no longer falls");
        assertNull(outcome.unusableReason(), "an rt model was refused for scoring below its baseline");
    }

    // The metrics were once a gate of their own: a run whose numbers would not parse was refused
    // outright, which meant any drift in how FragCast labels its metric lines threw away a model it
    // had genuinely written. Only the export decides now, so unreadable numbers make for a quiet
    // summary and nothing more.
    @Test
    public void aRunWhoseMetricsCouldNotBeReadIsStillUsable() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Loaded train n=2697 (0.16s), eval n=303",
                        "[t INFO] Baseline correlation 0.7800, MAE 34.688s",
                        "[t INFO] After fine-tuning: correlation 0.9200, MAE 12.400s",
                        "[t INFO] Wrote fine-tuned model (de-normalized to physical units, "
                                + "mu=49.4343 sd=40.0534) -> out.onnx"));
        assertTrue(Double.isNaN(outcome.baselineMetric), "the fixture's metrics still parse");
        assertTrue(Double.isNaN(outcome.finalMetric), "the fixture's metrics still parse");
        assertTrue(outcome.exported);
        assertNull(outcome.unusableReason(), "a written model was refused over an unreadable metric");
    }

    // Only the de-normalized export line names the standardization, so a run that took the plain
    // export path reports mu and sd as NaN. That is a quiet log, not a corrupt model: refusing it
    // would throw away a perfectly good fine-tune over a scale FragCast never stated.
    @Test
    public void aplainExportIsUsedEvenThoughItNamesNoScale() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Loaded train n=2697 (0.16s), eval n=303",
                        "[t INFO] Baseline: Pearson=0.7800 MAE=34.688s",
                        "[t INFO] Fine-tuned: Pearson=0.9200 Spearman=0.9100 MAE=12.400s RMSE=18.100s",
                        "[t INFO] Wrote fine-tuned model -> out.onnx"));
        assertTrue(outcome.exported);
        assertFalse(outcome.denormalizedExport, "a plain export was read as a de-normalized one");
        assertTrue(Double.isNaN(outcome.labelMean));
        assertNull(outcome.unusableReason(), "a plain export was refused over a scale it never named");
    }

    // Standardizing an empty target set gives a NaN mean, which the exporter folds into the weights
    // and then reports success. Every prediction that file makes is NaN, so there is nothing to use.
    @Test
    public void aDegenerateStandardizationIsUnusable() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(), Arrays.asList(
                "[t INFO] Loaded train n=0 (0.01s), eval n=303",
                "[t INFO] Baseline: Pearson=0.7800 MAE=34.688s",
                "[t INFO] Fine-tuned: Pearson=0.9900 Spearman=0.9900 MAE=1.000s RMSE=1.000s",
                "[t INFO] Wrote fine-tuned model (de-normalized to physical units, mu=NaN sd=0.0000) -> out.onnx"));
        assertNotNull(outcome.unusableReason(), "a NaN-standardized model was used");
    }

    @Test
    public void aRunThatWroteNothingIsUnusable() {
        List<String> noExport = RT_LOG.subList(0, RT_LOG.size() - 1);
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(), noExport);
        assertFalse(outcome.exported);
        assertNotNull(outcome.unusableReason());

        assertNotNull(FragCastFineTuneOutcome.parse("rt", 1, existingFile(), RT_LOG)
                .unusableReason(), "a failing exit code was used");
        assertNotNull(FragCastFineTuneOutcome.parse("rt", 0, new File("nope.onnx"), RT_LOG)
                .unusableReason(), "a missing weights file was used");
    }

    // A library with nothing to train a task on is an ordinary thing - no ion mobility in the data
    // means no ion mobility in the library - and FragCast says so with its own exit code. Telling
    // that apart from a broken run by reading the log text would make the wording an interface.
    @Test
    public void alibraryWithNothingToTrainOnIsSkippedNotFailed() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("im",
                FragCastFineTuneOutcome.EXIT_NO_TRAINING_DATA, existingFile(), Arrays.asList(
                        "[t WARN] lib.tsv: skipped 26468 of 32023 precursors that FragCast cannot train on",
                        "[t ERROR] --train has 0 precursor(s) FragCast can train on; at least 2 are needed"));
        assertTrue(outcome.noTrainingData(), "the no-data exit code was read as something else");
    }

    // Any other non-zero exit is a failure, and must not be quietly skipped as though the library
    // simply had nothing in it.
    @Test
    public void anordinaryFailureIsNotMistakenForAnEmptyLibrary() {
        for (int code : new int[] {1, 2, 101, -1}) {
            assertFalse(FragCastFineTuneOutcome.parse("rt", code, existingFile(), RT_LOG).noTrainingData(),
                    "exit code " + code + " was read as an empty library");
        }
    }

    // FragCast parses --custom-mods before it reads the library and, at the first entry it cannot
    // parse, prints one "error: --custom-mods: ..." line and exits 1. That line is what tells a
    // refusal every task would repeat apart from any other failure, so its reason is read out whole;
    // no other line, and no run that exited 0, is taken for one.
    @Test
    public void aRefusalOfTheCustomModsIsReadOutOfItsErrorLine() {
        String reason = "--custom-mods: custom mod 'MyPTM@A,H(2)O(2)S(2),H(1)O(1),97.94962,' must "
                + "have 4 comma-separated fields (name@site,composition,loss_composition,mass)";
        List<String> refused = Arrays.asList("[2026-12-04 21:27:47 INFO] FragCast v0.7.0",
                "error: " + reason);
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 1, existingFile(), refused);
        assertEquals(reason, outcome.customModsRefusal);
        assertNotNull(outcome.unusableReason());
        assertFalse(outcome.noTrainingData());

        assertNull(FragCastFineTuneOutcome.parse("rt", 0, existingFile(), refused).customModsRefusal,
                "a run that exited 0 was read as a refusal");
        assertNull(FragCastFineTuneOutcome.parse("rt", 1, existingFile(),
                Arrays.asList("error: --train: no such file lib.tsv")).customModsRefusal,
                "another fatal error was read as a refusal of the custom mods");
        assertNull(FragCastFineTuneOutcome.parse("rt", 1, existingFile(), RT_LOG).customModsRefusal);
    }

    // FragCast decides whether a training set is big enough to learn from, by selecting the best
    // epoch against its own held-out slice. A size floor here would override that with a number
    // MSBooster invented, so even a handful of precursors produces a model like any other.
    @Test
    public void asmallTrainingSetIsUsedWhateverItsSize() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Loaded train n=7 (0.01s), eval n=1",
                        "[t INFO] Baseline: Pearson=0.7800 MAE=34.688s",
                        "[t INFO] Fine-tuned: Pearson=0.7830 Spearman=0.7800 MAE=34.100s RMSE=40.100s",
                        "[t INFO] Wrote fine-tuned model (de-normalized to physical units, "
                                + "mu=49.4343 sd=40.0534) -> out.onnx"));
        assertEquals(7, outcome.trainCount);
        assertNull(outcome.unusableReason(), "a 7-precursor run was refused on size");
    }

    // The held-out slice is FragCast's own, and an empty one means it selected the best epoch
    // against nothing. The count is worth reading in the log, but the weights it wrote are still
    // the weights the user asked for.
    @Test
    public void amodelScoredAgainstAnEmptyHoldoutIsStillUsed() {
        FragCastFineTuneOutcome outcome = FragCastFineTuneOutcome.parse("rt", 0, existingFile(),
                Arrays.asList(
                        "[t INFO] Loaded train n=2697 (0.16s), eval n=0",
                        "[t INFO] Baseline: Pearson=0.7800 MAE=34.688s",
                        "[t INFO] Fine-tuned: Pearson=0.9200 Spearman=0.9100 MAE=12.400s RMSE=18.100s",
                        "[t INFO] Wrote fine-tuned model (de-normalized to physical units, "
                                + "mu=49.4343 sd=40.0534) -> out.onnx"));
        assertEquals(0, outcome.evalCount);
        assertNull(outcome.unusableReason(), "a model was refused for the size of FragCast's holdout");
    }

    /** A real, non-empty file standing in for exported weights. */
    private static File existingFile() {
        return new File("pom.xml");
    }
}
