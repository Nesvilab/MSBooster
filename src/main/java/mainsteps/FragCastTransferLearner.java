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

package mainsteps;

import allconstants.Constants;
import allconstants.FragCastWeights;
import modelcallers.FragCastFineTuneCaller;
import modelcallers.FragCastFineTuneJob;
import modelcallers.FragCastFineTuneOutcome;
import modelcallers.FragCastProcess;
import transferlearn.fragcast.FragCastModelBundle;

import java.io.File;
import java.io.IOException;

import static utils.Print.printInfo;
import static utils.Print.printWarn;

/**
 * Fine-tunes FragCast on a spectral library the user supplies, locally.
 *
 * <p>This is the second transfer-learning option MSBooster offers. The first, in
 * {@code transferlearn}, uploads a spectral library to a training server, waits in its queue, and
 * downloads a model. This one needs no server, no account and no network: FragCast trains on the
 * CPU of the machine it is running on.
 *
 * <p>The work of one fine-tune is here; who asks for it is {@link
 * transferlearn.FragCastLocalWorkflow}. Each task FragCast can serve is trained separately, and what
 * it exports is gathered into one zip. Predicting with those models is a separate run, told to load
 * that zip - so this class produces a model and nothing else.
 *
 * <p>Every model FragCast exports is used. Whether a fine-tune was worth doing is FragCast's
 * judgement and the user's, not MSBooster's: FragCast selects the best epoch against its own
 * held-out slice, so nothing here sets a training-set floor, an improvement threshold or a holdout
 * fraction - each of those would override a decision already made, with a number MSBooster invented,
 * and would leave the user asking for a fine-tuned model and silently getting the pretrained one.
 * The only thing checked is that there is a weights file to name.
 *
 * <p>The supplied library's targets are taken as they stand, which puts one thing in the user's
 * hands: {@code NormalizedRetentionTime} is trained on directly, so a library holding gradient
 * minutes teaches the model to predict that gradient's minutes rather than an index meaning the same
 * thing in every run. Nothing downstream will catch that; the library is where it has to be right.
 *
 * <p>Which of a library's entries can be trained on at all is FragCast's to decide and to report:
 * it refuses a peptide it cannot represent as written rather than quietly mangling it, and says how
 * many it refused. It also leaves out the decoys, told apart by the decoy tag MSBooster was given
 * ({@link Constants#decoyPrefix}), the in-source fragments a FragSpecLib library flags, and the
 * poorly localized precursors it flags when {@link Constants#FragCastMinSiteProb} asks it to, and
 * says how many.
 */
public class FragCastTransferLearner {
    /** Stem of the one-file model a fine-tune writes, without the {@code .zip}. */
    public static final String DEFAULT_BUNDLE_BASENAME = "FragCast-finetuned";

    /**
     * A task failed, or wrote no weights, while {@link Constants#FragCastFineTuneCmdOpts}
     * was handing FragCast options of the user's own, or FragCast refused the custom mods every task
     * is handed. The message says which and names them; the caller reports it and stops.
     */
    public static class CmdOptsFailure extends Exception {
        CmdOptsFailure(String message) {
            super(message);
        }
    }

    /** One fine-tune, run to completion. The seam a test stands in for FragCast through. */
    interface Trainer {
        FragCastFineTuneOutcome fineTune(FragCastFineTuneJob job) throws Exception;
    }

    /**
     * Run every task FragCast can be fine-tuned for, and take every model it exported. There is no
     * subset to choose: a property the library carries no measurement for is FragCast's to skip and
     * to report, which it does per task, so naming one here would only be a second opinion on a
     * question already answered.
     *
     * <p>A task that fails, or finishes without a weights file, costs only that task - unless
     * {@link Constants#FragCastFineTuneCmdOpts} is set, and then it ends the run (see
     * {@link #stopIfTheCmdOptsMayBeTheCause}). A task FragCast refused the custom mods in ends it
     * whatever is set (see {@link #stopIfFragCastRefusedTheCustomMods}). A library with nothing to
     * train a task on, and a task that would overwrite its own starting weights, are skipped either
     * way: neither says anything about the options.
     *
     * @param trainLibrary the library itself, passed to FragCast unchanged
     * @param fast start the MS2 task from FragCast's small/fast Spec weights rather than the
     *             Conformer ones. Both are fine-tunable; this only decides which file it patches.
     * @return {@code before} with each fine-tuned model substituted in
     * @throws CmdOptsFailure when a task failed with the user's options set, or FragCast refused the
     *                        custom mods; no later task is run
     */
    public static FragCastWeights fineTuneAll(FragCastWeights before, File trainLibrary, File dir,
                                              boolean fast) throws CmdOptsFailure {
        //echoed rather than captured: FragCast's warnings, its errors and the lines naming the weights
        //it read and wrote are the task's run log
        return fineTuneAll(before, trainLibrary, dir, fast,
                job -> FragCastFineTuneCaller.fineTune(job, true));
    }

    static FragCastWeights fineTuneAll(FragCastWeights before, File trainLibrary, File dir,
                                       boolean fast, Trainer trainer) throws CmdOptsFailure {
        String modelDir = FragCastProcess.resolveModelDir();
        FragCastWeights accepted = before;
        for (String task : FragCastWeights.TASKS) {
            String name = modelName(task);
            File saveOnnx = new File(dir, "FragCast-" + task.toUpperCase() + ".finetuned.onnx");
            String startFrom = startingWeights(task, before, modelDir, fast);
            if (sameFile(startFrom, saveOnnx)) {
                //FragCast writes the export as a patched copy of the model it started from, so a run
                //pointed at its own output would overwrite the user's weights with an unvalidated
                //model - and the path would be unchanged, so nothing downstream could tell
                printWarn("Skipped the " + name + " model: it would be fine-tuned from " +
                        startFrom + " and written back over it. Point the fine-tune somewhere else " +
                        "with --output-dir, or unset the parameter naming that model.");
                continue;
            }
            FragCastFineTuneJob job = FragCastFineTuneJob.forTask(task, trainLibrary,
                    startFrom, saveOnnx);
            printInfo("Fine-tuning the FragCast " + name + " model");
            FragCastFineTuneOutcome outcome;
            try {
                outcome = trainer.fineTune(job);
            } catch (Exception e) {
                stopIfTheCmdOptsMayBeTheCause(task, "it failed (" + e + ")");
                printWarn("Fine-tuning the FragCast " + name + " model failed (" + e + ")");
                continue;
            }
            if (outcome.noTrainingData()) {
                //fewer than 2 precursors this model can learn from - none at all when the library
                //has no ion mobility, most often. Not a failure: there is simply no fine-tuned model
                //to be had, and FragCast has already said why.
                printInfo("Skipped the " + name + " model: fewer than 2 precursors in the library have "
                        + measurement(task) + " FragCast can train on");
                continue;
            }
            stopIfFragCastRefusedTheCustomMods(task, outcome);
            String reason = outcome.unusableReason();
            if (reason != null) {
                stopIfTheCmdOptsMayBeTheCause(task, "it wrote no usable model: " + reason);
                //not a verdict on the fine-tune: there is no weights file to point the next
                //prediction pass at, so this run has nothing new to predict this property with
                printWarn("No usable fine-tuned " + name + " model was written: " + reason);
                continue;
            }
            accepted = accepted.withTask(task, saveOnnx.getAbsolutePath());
        }
        return accepted;
    }

    /** A task's model as FragCast's own log names it: RT, IM or Spec. */
    private static String modelName(String task) {
        switch (task) {
            case "rt":
                return "RT";
            case "im":
                return "IM";
            default:
                return "Spec";
        }
    }

    /** What a task's model learns from, as the skip line names it. */
    private static String measurement(String task) {
        switch (task) {
            case "rt":
                return "a retention time";
            case "im":
                return "an ion mobility";
            default:
                return "a spectrum";
        }
    }

    /**
     * End the run over a failed task when the user handed FragCast options of their own, and do
     * nothing when they did not.
     *
     * <p>Without options, a task that fails costs only that task: the other tasks' models are still
     * worth having, and the pretrained one stands in for the rest. With options, the options are the
     * likeliest cause - a typo, or a flag one of the three tasks refuses, as rt and im refuse
     * {@code --fast} - and every task is handed the same ones, so the next would most likely fail
     * the same way after hours of training. Carrying on would also end in success: the step would
     * report a fine-tuned model made without what the user asked for, or none at all, and exit 0.
     */
    private static void stopIfTheCmdOptsMayBeTheCause(String task, String what)
            throws CmdOptsFailure {
        if (!FragCastFineTuneCaller.hasCmdOpts()) {
            return;
        }
        String param = FragCastFineTuneCaller.CMD_OPTS_PARAM;
        throw new CmdOptsFailure("The FragCast " + task + " fine-tune stopped this run: " + what +
                ". The options in " + param + " are the likely cause. Every task is handed the " +
                "same ones, so each must be a flag the rt, im and spec fine-tunes all accept; " +
                "the output above shows what went wrong. " + param + " is: " +
                Constants.FragCastFineTuneCmdOpts.trim());
    }

    /**
     * End the run when FragCast refused the modifications outside UniMod it was handed with
     * {@code --custom-mods}, and do nothing when it did not.
     *
     * <p>Every task is handed the same string, and FragCast parses it before it reads the library,
     * so the task that refused it is no different from the ones after it: each would refuse it at
     * once. Carrying on would end as {@link #stopIfTheCmdOptsMayBeTheCause} describes - no model at
     * all, and exit 0 - where, before MSBooster handed the string on, the same run trained models
     * that only left the labelled precursors out. Unlike that check, this one does not guess at a
     * cause: it acts on FragCast's own refusal ({@link FragCastFineTuneOutcome#customModsRefusal}),
     * so a task that fails for any other reason with {@link Constants#FragCastCustomMods} set still
     * costs only that task, as it does with the two filter parameters set.
     */
    private static void stopIfFragCastRefusedTheCustomMods(String task,
                                                           FragCastFineTuneOutcome outcome)
            throws CmdOptsFailure {
        if (outcome.customModsRefusal == null) {
            return;
        }
        //FragCast keeps the last of a repeated flag, so a --custom-mods among the user's options is
        //the one it refused
        String source = FragCastFineTuneCaller.cmdOpts().contains("--custom-mods")
                ? "the --custom-mods in " + FragCastFineTuneCaller.CMD_OPTS_PARAM
                : "--custom-mods, or the FragCastCustomMods parameter, which FragPipe fills from " +
                  "its Custom modifications field";
        throw new CmdOptsFailure("The FragCast " + task + " fine-tune stopped this run: FragCast " +
                "refused the modifications outside UniMod it was handed (" +
                outcome.customModsRefusal + "). Every task is handed the same ones, so every task " +
                "would refuse them. They come from " + source + "; correct the entry FragCast names.");
    }

    /**
     * The weights a task starts from: whatever this job predicts with, which is the pretrained model
     * unless the user pointed a parameter at one of their own. Naming the file explicitly matters -
     * FragCast's own default for the ion-mobility task is derived from the retention-time path by
     * string substitution.
     */
    private static String startingWeights(String task, FragCastWeights before, String modelDir,
                                          boolean fast) {
        String configured = before.forTask(task);
        if (!configured.isEmpty()) {
            return configured;
        }
        if (modelDir == null || modelDir.isEmpty()) {
            return ""; //let FragCast resolve its own bundled weights
        }
        return new File(modelDir, FragCastFineTuneJob.weightsFileName(task, fast)).getPath();
    }

    /** Do these two paths name the same file on disk, whatever they look like as strings? */
    private static boolean sameFile(String path, File file) {
        if (path == null || path.isEmpty()) {
            return false;
        }
        try {
            return new File(path).getCanonicalFile().equals(file.getCanonicalFile());
        } catch (IOException e) {
            return new File(path).getAbsoluteFile().equals(file.getAbsoluteFile());
        }
    }

    /**
     * Gather the accepted models into one zip beside them.
     *
     * <p>What this buys is that a fine-tune produces one thing rather than three. What a user
     * copies to another machine, or hands to the MSBooster panel in FragPipe, is one file - and the
     * loose ONNX files that went into it are removed once it exists ({@link #deleteLooseModels}).
     *
     * <p>Failing to write it is reported and not raised: the loose models are still on disk, in
     * {@code dir}, and the warning names it.
     *
     * @return the bundle, or {@code null} if there was nothing to bundle or it could not be written
     */
    public static File writeBundle(FragCastWeights accepted, File dir, String basename) {
        try {
            return FragCastModelBundle.write(accepted, new File(dir, basename + ".zip"));
        } catch (IOException e) {
            printWarn("Could not write the FragCast model bundle (" + e.getMessage() +
                    "); the fine-tuned models are still in " + dir.getPath());
            return null;
        }
    }

    /**
     * Remove the loose ONNX files a fine-tune wrote, now that a bundle holds them.
     *
     * <p>Only ever called once a bundle has actually been written. Without one the loose files are
     * the only copy of what the fine-tune produced, so they are kept.
     *
     * <p>Only files this run produced are removed. A task that was skipped still names whatever it
     * started from - the shipped pretrained weights, or a model the user pointed a parameter at -
     * and those are not this run's to delete, which is what comparing against {@code before} decides.
     */
    public static void deleteLooseModels(FragCastWeights accepted, FragCastWeights before) {
        for (String task : FragCastWeights.TASKS) {
            String path = accepted.forTask(task);
            if (path.isEmpty() || path.equals(before.forTask(task))) {
                continue;
            }
            File file = new File(path);
            if (file.isFile() && !file.delete()) {
                printWarn("Could not remove " + file.getPath() + "; it is a copy of what the " +
                        "bundle already holds, and can be deleted by hand");
            }
        }
    }
}
