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

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

import static utils.Print.printError;
import static utils.Print.printInfo;
import static utils.Print.printWarn;

/**
 * The one place a FragCast child process is started, shared by prediction
 * ({@link FragCastModelCaller}) and fine-tuning ({@link FragCastFineTuneCaller}).
 *
 * <p>It exists because the child's <i>environment</i> is part of FragCast's contract, and getting it
 * wrong fails quietly rather than loudly:
 *
 * <ul>
 *   <li>{@code FRAGCAST_MODEL_DIR} tells FragCast where its pretrained weights live. Without it a
 *       relocated binary falls back to the directory baked in when it was compiled.</li>
 *   <li>{@code OMP_NUM_THREADS}/{@code OPENBLAS_NUM_THREADS} are set to 1. FragCast parallelizes
 *       across peptides itself, so a multi-threaded BLAS underneath it oversubscribes every core.
 *       (FragCast also pins BLAS internally; setting them is belt and braces for other builds.)</li>
 *   <li>{@code RUST_LOG} is forced to {@code info}. FragCast announces a completed export with a
 *       "Wrote fine-tuned model" line printed at info level, and that line is the only evidence
 *       {@link FragCastFineTuneOutcome#unusableReason()} has that a model was written at all, so an
 *       inherited {@code RUST_LOG=warn} would hide it and a perfectly good fine-tuned model would be
 *       discarded for an export nobody saw.</li>
 *   <li>FragCast's diagnostic variables are removed. Each of {@code RT_DUMP}, {@code SPEC_DUMP},
 *       {@code SPEC_GRADCHECK} and friends makes it dump some state and return <em>successfully</em>
 *       without training or predicting, so one inherited from the user's shell would produce an
 *       exit code of 0 and no model.</li>
 * </ul>
 *
 * <p>All FragCast output goes to stderr, so the two streams are merged and every line is captured
 * for the caller to parse. Nothing here calls {@code System.exit}: it returns the exit code and lets
 * the caller decide whether a failure is fatal.
 */
public class FragCastProcess {
    /**
     * FragCast's own log prefix: {@code [2026-08-23 12:19:31 INFO] }.
     *
     * <p>Echoing a line whole prints two timestamps and two level tags. {@link #echo} prints the
     * message once, under MSBooster's own stamp at the level FragCast gave it ({@link #level}), so a
     * FragCast warning - the one that matters says a library is too large to finish - still reads
     * as a warning. DIA-NN needs none of this because it stamps nothing itself.
     */
    private static final java.util.regex.Pattern LOG_PREFIX = java.util.regex.Pattern.compile(
            "^\\[\\d{4}-\\d{2}-\\d{2} \\d{2}:\\d{2}:\\d{2} (TRACE|DEBUG|INFO|WARN|ERROR)]\\s?(.*)$");

    /** The line as it should be printed, with FragCast's own prefix taken off when it has one. */
    static String message(String line) {
        java.util.regex.Matcher m = LOG_PREFIX.matcher(line);
        return m.matches() ? m.group(2) : line;
    }

    /**
     * The level this line prints at on MSBooster's console: {@code WARN} or {@code ERROR} for a
     * line FragCast stamped so, {@code ERROR} for the unstamped {@code error: <message>} line its
     * main prints when it stops, and {@code INFO} for everything else. Any other line it did not
     * stamp - a panic, an allocation failure - is passed through as information, and the exit code
     * the caller reports is what says the run failed.
     */
    static String level(String line) {
        java.util.regex.Matcher m = LOG_PREFIX.matcher(line);
        if (m.matches()) {
            return "WARN".equals(m.group(1)) || "ERROR".equals(m.group(1)) ? m.group(1) : "INFO";
        }
        return line.startsWith("error: ") ? "ERROR" : "INFO";
    }

    /** Put one line of FragCast's output on the console, at its own level. */
    static void echo(String line) {
        switch (level(line)) {
            case "WARN":
                printWarn(message(line));
                break;
            case "ERROR":
                printError(message(line));
                break;
            default:
                printInfo(message(line));
        }
    }

    /** FragCast variables that make it return early, successfully, having done no real work. */
    private static final List<String> DIAGNOSTIC_VARS = Arrays.asList(
            "RT_DUMP", "SPEC_DUMP", "SPEC_GRADCHECK", "SPEC_HEAD_ONLY",
            "SPEC_DUMP_SA", "SPEC_DUMP_BASELINE", "SPEC_DUMP_FINAL",
            "FAST_SPEC_ONNX", "FAST_SPEC_FIXTURE");

    /**
     * How FragCast's one fatal-exit line ({@code error: <message>} on stderr) starts when the
     * {@code --custom-mods} it was handed could not be parsed: main.rs puts the flag in front of the
     * message. {@link FragCastFineTuneOutcome} reads the same prefix.
     */
    static final String CUSTOM_MODS_REFUSAL = "error: --custom-mods: ";

    /** The outcome of one FragCast invocation: its exit code and everything it printed. */
    public static class Result {
        public final int exitCode;
        public final List<String> output;

        Result(int exitCode, List<String> output) {
            this.exitCode = exitCode;
            this.output = Collections.unmodifiableList(output);
        }

        public boolean succeeded() {
            return exitCode == 0;
        }

        /**
         * What this exit code means in words, or empty when nothing is known about it.
         *
         * <p>The codes a native process dies by say nothing to the person reading the log:
         * {@code -1073740791} is how a FASTA-scale library reports that it ran out of memory, and a
         * run that spent four hours getting there deserves better than the number. The DIA-NN caller
         * translates its own three the same way, and for the same reason.
         *
         * <p>The allocation failure is read off what FragCast printed rather than off the code alone,
         * because {@code 0xC0000409} is Rust's abort for any panic that cannot unwind - the message
         * is what separates "out of memory" from the rest of them.
         *
         * <p>A {@code --custom-mods} FragCast refused is read off its {@code error:} line too. The
         * line names the entry FragCast could not read but not where the string came from: the
         * {@link Constants#FragCastCustomMods} parameter, the {@code --custom-mods} of
         * {@link transferlearn.FragCastPredictor} that overrides it, or a {@code --custom-mods} among
         * {@link Constants#FragCastLibraryCmdOpts}. Only a library prediction and rescoring are
         * diagnosed here ({@link FragCastModelCaller#failure}), and FragPipe hands its custom
         * modifications to neither - only to a fine-tune, whose refusal
         * {@link mainsteps.FragCastTransferLearner} reports - so this message does not send the
         * person to FragPipe's field.
         */
        public String diagnosis() {
            if (succeeded()) {
                return "";
            }
            for (String line : output) {
                if (line.startsWith(CUSTOM_MODS_REFUSAL)) {
                    return "FragCast refused the modifications outside UniMod it was handed (" +
                            line.substring("error: ".length()) + "). They come from --custom-mods, " +
                            "or the FragCastCustomMods parameter, unless FragCast options of your own " +
                            "carry a --custom-mods; correct the entry FragCast names.";
                }
                if (line.contains("memory allocation of") && line.contains("failed")) {
                    return "FragCast ran out of memory. A library is held whole until it is written, " +
                            "so the peptide list is the thing to cut: narrow the charge range, or " +
                            "lower fragCastTopN. FragCast reports the size it projects when it starts.";
                }
            }
            switch (exitCode) {
                case 137:
                    return "FragCast was killed for using too much memory.";
                case -1073741515: //0xC0000135, STATUS_DLL_NOT_FOUND
                    return "FragCast could not start: a runtime DLL is missing. The Microsoft Visual " +
                            "C++ Redistributable is the usual one, at " +
                            "https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist";
                case -1073741819: //0xC0000005, STATUS_ACCESS_VIOLATION
                    return "FragCast crashed with an access violation.";
                case -1073740791: //0xC0000409, what Rust aborts with
                    return "FragCast aborted. Its last lines above say why.";
                default:
                    return "";
            }
        }

        /** The last {@code n} lines, to show a failure whose output was not echoed as it arrived. */
        public List<String> tail(int n) {
            return output.subList(Math.max(0, output.size() - n), output.size());
        }
    }

    /**
     * Append {@code --license <file>} to a FragCast command line when {@link Constants#FragCastLicense}
     * names one, and nothing when it is empty.
     *
     * <p>A commercial FragCast looks for its license under its own folder unless it is told where the
     * license is, and the caller - FragPipe above all - keeps it somewhere else. An empty param hands
     * FragCast the command line it always had, so a FragCast that predates the flag still runs. Both
     * command builders call this after every flag FragCast has always been given, so those keep
     * their positions; only a library's {@code --meta} and the user's own options follow it.
     */
    static void appendLicense(List<String> command) {
        String license = Constants.FragCastLicense;
        if (license != null && !license.isEmpty()) {
            command.add("--license");
            command.add(license);
        }
    }

    /**
     * {@code --custom-mods <spec>} with {@link Constants#FragCastCustomMods}, trimmed, or nothing
     * when it is blank.
     *
     * <p>FragCast resolves each inline {@code [mass]} of a peptide against the modifications it is
     * handed here first, those the weights it loads carry second and its own UniMod table last. A
     * mass found in none of them has no composition, so FragCast featurizes the residue as
     * unmodified - still using the mass for m/z - and leaves a training precursor carrying it out of
     * a fine-tune, so a label outside UniMod is never learned. A fine-tune is therefore where the
     * modifications have to be named: FragCast 0.11.0 or newer stores them in the model it exports
     * (its ONNX metadata, under {@code custom_mods}) and registers them itself whenever it loads that
     * model, so a library prediction or a rescoring with those weights needs none. Every FragCast
     * task reads the flag before it featurizes anything, so both command builders hand it on, when
     * it is set: the library prediction and rescoring through
     * {@link FragCastModelCaller#buildCommand}, each fine-tune through
     * {@link FragCastFineTuneCaller#buildCommand}. Each puts it after MSBooster's own flags and before
     * the user's options, so FragCast, which takes the last value of a repeated flag, lets a
     * {@code --custom-mods} of the user's own override it.
     *
     * <p>The string is FragPipe's: {@code ;}-separated entries, each
     * {@code name@site,composition,loss_composition,mass}. MSBooster does not parse it, so whatever
     * FragCast accepts in it - and refuses - is FragCast's to say. A blank value hands FragCast the
     * command line it always had, so a FragCast that predates the flag still runs.
     */
    public static List<String> customModsArgs() {
        String mods = Constants.FragCastCustomMods;
        if (mods == null || mods.trim().isEmpty()) {
            return Collections.emptyList();
        }
        return Arrays.asList("--custom-mods", mods.trim());
    }

    //an argument a shell reads as one word as it stands; anything else - a space, the parentheses
    //and semicolons of a --custom-mods string, a comma PowerShell would make a list of, an empty
    //decoy tag - is quoted when the command is printed
    private static final Pattern PLAIN_ARGUMENT = Pattern.compile("[A-Za-z0-9_./\\\\:=+@%-]+");

    /**
     * A FragCast command line as text a person can paste into a shell: the arguments joined by
     * spaces, each one that is empty or holds a character a shell would split on or interpret
     * wrapped in double quotes. Double quotes are what cmd, PowerShell and a POSIX shell all read as
     * one argument for what these commands hold - paths with spaces in them, and the {@code ( ) ; ,}
     * that every {@code --custom-mods} string carries, which joined as they stand made the command
     * MSBooster asks a user to run a syntax error. For printing only: the process itself is started
     * from the list, argument by argument.
     */
    public static String displayCommand(List<String> command) {
        StringBuilder line = new StringBuilder();
        for (String arg : command) {
            if (line.length() > 0) {
                line.append(' ');
            }
            if (PLAIN_ARGUMENT.matcher(arg).matches()) {
                line.append(arg);
            } else {
                line.append('"').append(arg.replace("\"", "\\\"")).append('"');
            }
        }
        return line.toString();
    }

    /**
     * Run FragCast to completion.
     *
     * @param command the full command line, {@code command.get(0)} being the executable
     * @param verbose whether to echo FragCast's output as it arrives
     */
    public static Result run(List<String> command, boolean verbose) throws IOException, InterruptedException {
        ProcessBuilder builder = new ProcessBuilder(command);
        Map<String, String> env = builder.environment();

        String modelDir = resolveModelDir();
        if (modelDir != null && !modelDir.isEmpty()) {
            env.put("FRAGCAST_MODEL_DIR", modelDir);
        }
        env.put("OMP_NUM_THREADS", "1");
        env.put("OPENBLAS_NUM_THREADS", "1");
        env.put("RUST_LOG", "info");
        for (String var : DIAGNOSTIC_VARS) {
            env.remove(var);
        }

        builder.redirectErrorStream(true);
        Process process = builder.start();

        ArrayList<String> output = new ArrayList<>();
        try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream()))) {
            String line;
            while ((line = reader.readLine()) != null) {
                output.add(line);
                if (verbose) {
                    echo(line);
                }
            }
        } catch (IOException | RuntimeException e) {
            //nothing will read this process again, so it would sit there indefinitely
            process.destroy();
            throw e;
        }
        return new Result(process.waitFor(), output);
    }

    /**
     * Resolve the directory holding FragCast's pretrained ONNX weights, to be exported as
     * {@code FRAGCAST_MODEL_DIR}. An explicit {@link Constants#FragCastModelDir} param takes
     * precedence; otherwise the directory is derived from the FragCast executable's location, trying
     * both the layout MSBooster ships ({@code pretrained_models} beside or above the exe) and the
     * one FragCast's own repository uses ({@code data/pretrained_models}), so a developer build and
     * an installed build both resolve. Each candidate must actually contain
     * {@code FragCast-RT.onnx}. Returns {@code null} when nothing resolves, leaving FragCast to fall
     * back to its own bundled-model lookup.
     */
    public static String resolveModelDir() {
        if (Constants.FragCastModelDir != null && !Constants.FragCastModelDir.isEmpty()) {
            return Constants.FragCastModelDir;
        }
        if (Constants.FragCast == null || Constants.FragCast.isEmpty()) {
            return null;
        }
        File dir = new File(Constants.FragCast).getAbsoluteFile().getParentFile();
        //walk up from the executable: tools/FragCast/windows/fragcast.exe finds
        //tools/FragCast/pretrained_models, and target/debug/fragcast.exe finds data/pretrained_models
        for (int i = 0; i < 4 && dir != null; i++) {
            for (String relative : new String[] {"pretrained_models", "data/pretrained_models"}) {
                File candidate = new File(dir, relative);
                if (new File(candidate, "FragCast-RT.onnx").isFile()) {
                    return candidate.getPath();
                }
            }
            dir = dir.getParentFile();
        }
        return null;
    }
}
