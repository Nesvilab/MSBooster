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

import java.io.File;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * What one FragCast fine-tuning run reported, and whether it left a weights file to predict with.
 *
 * <p>A fine-tune prints no metrics, epochs or training and holdout sizes, so three things are read:
 * the exit code, the line that announces the export, and the {@code error: --custom-mods: ...} line
 * FragCast stops with when it cannot parse the modifications it was handed.
 *
 * <p>FragCast tells its degenerate paths apart itself. When {@code --train} leaves fewer than 2
 * precursors to train on and no {@code --eval} is given, it writes nothing and exits
 * {@link #EXIT_NO_TRAINING_DATA}, which {@link #noTrainingData} reads as a task to skip. A retention
 * time or ion mobility model whose label mean is not finite or whose deviation is no larger than
 * its floor (no training labels, as an empty training set beside an {@code --eval} the user named
 * leaves, or all of them the same) would predict NaN or one constant everywhere, so FragCast writes
 * no file and exits 1. An exit code of 0 is still not enough on its own: an option of the
 * user's can make a task exit 0 without exporting, as an {@code rt --grid} sweep does. So
 * {@link #unusableReason} asks the one question that decides anything, which is whether there is an
 * ONNX file to point {@code --rt-onnx}, {@code --im-onnx} or {@code --spec-onnx} at. A fine-tuned
 * model is never refused for being disappointing: how much it helped is FragCast's business and the
 * user's.
 */
public class FragCastFineTuneOutcome {
    //every FragCast line is prefixed "[yyyy-MM-dd HH:mm:ss LEVEL] "; strip it before matching
    private static final Pattern LOG_PREFIX = Pattern.compile("^\\[[^\\]]*\\]\\s*");

    //"Wrote fine-tuned model -> <path>", and "Wrote fine-tuned FAST model -> <path>" from the fast
    //MS2 model: missing that word read every fast fine-tune that wrote its weights as one that wrote
    //none. An older FragCast put "(de-normalized to physical units, mu=... sd=...)" before the arrow of a
    //retention time or ion mobility export, and that form is read too.
    private static final Pattern EXPORT =
            Pattern.compile("^Wrote fine-tuned (?:FAST )?model (?:\\(de-normalized [^)]*\\) )?-> ");
    //FragCast's one fatal-exit line is "error: <message>" on stderr, which reaches this parser merged
    //into the output; main.rs starts the message of a --custom-mods it could not parse with the flag
    private static final Pattern CUSTOM_MODS_REFUSED =
            Pattern.compile("^error: (--custom-mods: .*)$");

    /**
     * FragCast's exit code for "this library carries nothing this task can be trained on" - a
     * library with no ion mobility in it, most often. Not a failure, and deliberately a number
     * rather than a line of log text, so the two programs agree on it by contract.
     */
    public static final int EXIT_NO_TRAINING_DATA = 3;

    public final int exitCode;
    /** Where the run was told to write its weights ({@code --save-onnx}). */
    public final File savedOnnx;
    /** Did FragCast print the line that announces the export? */
    public final boolean exported;
    /**
     * Why FragCast refused the modifications it was handed with {@code --custom-mods}, as it said it
     * ({@code --custom-mods: custom mod 'X@C': composition: ...}), or {@code null} when it refused
     * none. FragCast parses the flag before it reads the library and exits 1 at the first entry it
     * cannot parse, so a task that refused it did no work at all - and every task handed the same
     * string refuses it the same way, which is what
     * {@link mainsteps.FragCastTransferLearner#fineTuneAll} stops the run over.
     */
    public final String customModsRefusal;

    FragCastFineTuneOutcome(int exitCode, File savedOnnx, boolean exported,
                            String customModsRefusal) {
        this.exitCode = exitCode;
        this.savedOnnx = savedOnnx;
        this.exported = exported;
        this.customModsRefusal = customModsRefusal;
    }

    /**
     * Did FragCast find nothing to train this task on? Then there is no model to be had and nothing
     * went wrong - the caller skips the task rather than reporting a failure.
     */
    public boolean noTrainingData() {
        return exitCode == EXIT_NO_TRAINING_DATA;
    }

    /** Parse one run's output. {@code savedOnnx} is where the run was told to write its weights. */
    public static FragCastFineTuneOutcome parse(int exitCode, File savedOnnx, List<String> output) {
        boolean exported = false;
        String customModsRefusal = null;

        for (String raw : output) {
            String line = LOG_PREFIX.matcher(raw).replaceFirst("").trim();

            Matcher m = CUSTOM_MODS_REFUSED.matcher(line);
            if (m.find()) {
                customModsRefusal = m.group(1);
                continue;
            }
            if (EXPORT.matcher(line).find()) {
                exported = true;
            }
        }
        //a refusal ends the process, so a run that exited 0 refused nothing, whatever it printed
        return new FragCastFineTuneOutcome(exitCode, savedOnnx, exported,
                exitCode != 0 ? customModsRefusal : null);
    }

    /**
     * Is there a fine-tuned weights file to predict with?
     *
     * <p>Every check below asks the same question - did this run leave an ONNX file behind that
     * {@code FragCastRtOnnx}, {@code FragCastImOnnx} or {@code FragCastSpecOnnx} can name - and none
     * of them looks at how well the model scored. A fine-tuned model is always used. FragCast selects
     * the best epoch against its own held-out slice, and how good is good enough is a judgement it
     * and the user make, not one MSBooster makes on their behalf.
     *
     * @return {@code null} when the exported model can be used, otherwise why there is none to use
     */
    public String unusableReason() {
        //this covers a retention time or ion mobility model whose label mean is not finite or whose
        //deviation is no larger than its floor (no training labels, or all of them the same):
        //FragCast refuses such a model itself now, writes no file and exits 1
        if (exitCode != 0) {
            return "FragCast exited with code " + exitCode;
        }
        if (!exported) {
            return "FragCast reported no exported model";
        }
        if (savedOnnx == null || !savedOnnx.isFile() || savedOnnx.length() == 0) {
            return "no weights were written to " + savedOnnx;
        }
        return null;
    }
}
