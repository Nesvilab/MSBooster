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

import allconstants.Constants;
import utils.CommandLineSplitter;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import static utils.Print.printInfo;

/**
 * Runs FragCast's fine-tuning tasks - the local, CPU-only counterpart to the server-based transfer
 * learning in {@code transferlearn}.
 *
 * <p>The same executable that predicts a spectral library also trains on one: {@code --task rt},
 * {@code --task im} and {@code --task spec} each read one training library, hold out a slice of it
 * to select the best epoch against, report the model's accuracy before and after, and write the
 * fine-tuned weights to {@code --save-onnx} as a patched copy of the model they started from. Nothing leaves the machine, and the result drops
 * straight back into {@code --task build-library} through {@code --rt-onnx}, {@code --im-onnx} or
 * {@code --spec-onnx}.
 *
 * <p>{@link #buildCommand} is the seam, in the same spirit as
 * {@link FragCastModelCaller#buildCommand}: the whole command-line contract is exercisable without
 * an installed executable. The command it builds is deliberately short: MSBooster names the task,
 * the library, the weights, the thread count, the decoy tag MSBooster was given
 * ({@link Constants#decoyPrefix}), by which FragCast leaves the decoys out of training, the
 * precursors of the library to leave out when {@link Constants#FragCastExcludeInSourceFragments} or
 * {@link Constants#FragCastMinSiteProb} asks for it ({@link #trainingFilterOpts}), the
 * modifications outside UniMod when {@link Constants#FragCastCustomMods} declares any, without which
 * FragCast leaves out every precursor carrying one, and, when {@link Constants#FragCastLicense} is
 * set, the license file of a commercial FragCast, and leaves
 * every hyperparameter - including how much of the library to hold out - to FragCast's own per-task
 * defaults. A user who wants another value passes FragCast's own flag through
 * {@link Constants#FragCastFineTuneCmdOpts}, which goes last.
 *
 * <p>MSBooster itself never adds five flags, each for a reason FragCast 0.3.0 shows: {@code --fast}
 * is refused by the rt and im tasks, and by the spec task alongside {@code --onnx} (a fast MS2
 * fine-tune is chosen by naming the fast weights, and it exports too); {@code --grid} runs an rt
 * sweep that never exports; {@code --extra-blocks} appends layers that have no representation in the
 * ONNX file and skips the export; and {@code --ce} is a no-op in the production MS2 model.
 * {@code --lora} exports, but logs its final cosine under a name {@link FragCastFineTuneOutcome}
 * does not read. Nothing filters the user's options, so any of them can still arrive through
 * {@link Constants#FragCastFineTuneCmdOpts}; a task that then writes no weights stops the run (see
 * {@link mainsteps.FragCastTransferLearner#fineTuneAll}).
 */
public class FragCastFineTuneCaller {
    /** The parameter {@link #cmdOpts} reads, as an error names it. */
    public static final String CMD_OPTS_PARAM = "FragCastFineTuneCmdOpts";
    /** The threshold parameter {@link #trainingFilterOpts} reads, as an error names it. */
    public static final String MIN_SITE_PROB_PARAM = "FragCastMinSiteProb";

    /**
     * The FragCast flags that leave precursors of the training library out of every task:
     * {@code --exclude-in-source-fragments} when {@link Constants#FragCastExcludeInSourceFragments}
     * is true, and {@code --min-site-prob <p>} when {@link Constants#FragCastMinSiteProb} is above 0.
     * With neither, none. FragCast reads the columns FragSpecLib writes to library.parquet, and
     * trains on a library without them unfiltered, with a warning.
     *
     * <p>These come from MSBooster's own parameters, not from the user's options:
     * {@link #hasCmdOpts} does not count them, so a task that fails with them set costs only that
     * task.
     *
     * @throws IllegalArgumentException when the threshold is not within [0, 1], which FragCast would
     *                                  refuse on every task
     */
    public static List<String> trainingFilterOpts() {
        List<String> opts = new ArrayList<>();
        if (Boolean.TRUE.equals(Constants.FragCastExcludeInSourceFragments)) {
            opts.add("--exclude-in-source-fragments");
        }
        Double p = Constants.FragCastMinSiteProb;
        if (p == null || !(p >= 0 && p <= 1)) {
            throw new IllegalArgumentException(MIN_SITE_PROB_PARAM + " must be within [0, 1], not " +
                    p + ".");
        }
        if (p > 0) {
            opts.add("--min-site-prob");
            opts.add(String.valueOf(p));
        }
        return opts;
    }

    /**
     * {@link Constants#FragCastFineTuneCmdOpts} as the arguments it adds to every task, or none when
     * it is blank.
     *
     * @throws IllegalArgumentException when it opens a quote it never closes
     */
    public static List<String> cmdOpts() {
        return CommandLineSplitter.split(Constants.FragCastFineTuneCmdOpts, CMD_OPTS_PARAM);
    }

    /** Does {@link Constants#FragCastFineTuneCmdOpts} hand FragCast anything of the user's own? */
    public static boolean hasCmdOpts() {
        String opts = Constants.FragCastFineTuneCmdOpts;
        return opts != null && !opts.trim().isEmpty();
    }

    /**
     * The FragCast command line for one fine-tuning run, then {@code --decoy-prefix} with
     * {@link Constants#decoyPrefix}, then {@link #trainingFilterOpts}, then {@code --custom-mods} when
     * {@link Constants#FragCastCustomMods} declares modifications outside UniMod (see
     * {@link FragCastProcess#customModsArgs}), then {@code --license} when
     * {@link Constants#FragCastLicense} names a file (see {@link FragCastProcess#appendLicense}), then
     * {@link #cmdOpts}. The user's options go after everything MSBooster names, so FragCast, which
     * takes the last value of a repeated flag, lets them override it.
     *
     * <p>FragCast leaves a precursor of the library out of every task as a decoy when each
     * {@code ;}-separated entry of its {@code ProteinId} starts with the tag, and reports how many it
     * left out: a decoy's measured values belong to whatever target peptide really produced them.
     * The tag is named even when it is empty. Left out, FragCast would fall back on its own
     * {@code rev_} and train on the decoys of a search with another tag; an empty one turns its decoy
     * check off, as it should for a search that names no tag.
     */
    static List<String> buildCommand(FragCastFineTuneJob job) {
        List<String> command = new ArrayList<>();
        command.add(Constants.FragCast);
        command.add("--task");
        command.add(job.task);
        command.add("--train");
        command.add(job.train.getAbsolutePath());
        if (!job.baseOnnx.isEmpty()) {
            //naming the weights explicitly also sidesteps FragCast's default for the ion-mobility
            //task, which is the retention-time path with its file name rewritten by substring
            command.add("--onnx");
            command.add(job.baseOnnx);
        }
        command.add("--save-onnx");
        command.add(job.saveOnnx.getAbsolutePath());
        command.add("--threads");
        command.add(String.valueOf(job.threads));
        //--val-frac is deliberately absent along with the rest. Without --eval it is what FragCast
        //holds out of --train to select the best epoch against, so pinning it - and pinning it to
        //zero, as this once did to reclaim training rows - would leave nothing to select on
        command.add("--decoy-prefix");
        command.add(Constants.decoyPrefix);
        command.addAll(trainingFilterOpts());
        //a training precursor carrying a mass FragCast cannot resolve is left out of the task, so a
        //label outside UniMod is learned only when its composition is declared here
        command.addAll(FragCastProcess.customModsArgs());
        FragCastProcess.appendLicense(command);
        command.addAll(cmdOpts());
        return command;
    }

    /**
     * Run one fine-tuning job to completion and parse what it reported.
     *
     * <p>Nothing here exits the JVM. It returns the outcome, failed or not; whether a failure ends
     * the run is {@link mainsteps.FragCastTransferLearner#fineTuneAll}'s decision, and it does only
     * while {@link Constants#FragCastFineTuneCmdOpts} is set, or when FragCast refused the custom
     * mods ({@link FragCastFineTuneOutcome#customModsRefusal}).
     */
    public static FragCastFineTuneOutcome fineTune(FragCastFineTuneJob job, boolean verbose)
            throws IOException, InterruptedException {
        List<String> command = buildCommand(job);
        printInfo("Fine-tuning the FragCast " + job.task + " model on " + job.train.getName() +
                ", with FragCast's own hyperparameters for the task" +
                (hasCmdOpts() ? " except where " + CMD_OPTS_PARAM + " sets them" : "") +
                ". FragCast reports how many of its precursors it could train on.");
        FragCastProcess.Result result = FragCastProcess.run(command, verbose);
        return FragCastFineTuneOutcome.parse(job.task, result.exitCode, job.saveOnnx, result.output);
    }

}
