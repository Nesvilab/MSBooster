# CLAUDE.md — MSBooster

## Logging & console output

Every runtime message goes through `utils.Print`:

- `printInfo(msg)`, `printWarn(msg)` and `printError(msg)` print one line to **stdout** as
  `yyyy-MM-dd HH:mm:ss [LEVEL] - msg` (`Print.dateFormat`). Do not add `System.out`/`System.err`
  prints for messages, and do not build the stamp anywhere else. The usage text printed on a bad
  command line is the exception.
- `MainClass.main` sets `Locale.US` before the first line, so dates and numbers print the same
  everywhere.

### Level conventions

| Level | Use for |
|---|---|
| `INFO` | The version line, one line per step, result lines, and automatic choices; see Console output. |
| `WARN` | A problem the run recovers from: skipped work, PSMs without a prediction, a regression that fell back to a constant score, a figure not drawn, a parameter that another one overrides. Never `INFO` with a "Warning:" prefix. |
| `ERROR` | Fatal only. One line that says what to fix, then exit 1 (`System.exit(1)`, or throw `FatalException`, which `MainClass.printFatal` prints as one line; `MainClass.run`'s catch and the uncaught-exception handlers of `MainClass`, `FragCastLocalWorkflow` and `FragCastPredictor` call it). No separate `Exiting` line. A stack trace is only for an unexpected exception (a bug), never for bad input that already has a clear message. The exception is FragCast's own lines: the relay prints them at FragCast's level, so a failed fine-tune task shows FragCast's `ERROR` lines although MSBooster carries on with a `WARN`. |

### Style

- Lead with a capitalized word: `"Rescored {pin} (k of N): N PSMs"`, `"Wrote library to {path} in Xs"`.
- Counts carry their unit, singular for one: `1 PSM`, `2 PSMs`. Seconds to one decimal,
  `String.format(Locale.US, "%.1fs", …)`.
- One line per message: no heading line with indented sub-items under it.

### Console output

A default run prints only these lines, plus warnings when they apply.

Rescoring (`mainsteps.MainClass`, FragCast predicting RT, IM and spectra):

```
MSBooster v1.17.1
FragCast v0.10.0                                   <- FragCast's lines, relayed
RT model: … / IM model: … / Spec model: …
Projected ~N rows; streaming in chunks of …
Predicting: 10% … 100%
Wrote N rows to … in Xs
Rescored <pin> (1 of N): N PSMs                    <- PercolatorFormatter.rescoredLine, one per pin, after its edited pin and figures are written
Rescored N pin files in Xs                         <- MainClass.run, just before System.exit(0)
```

Local fine-tuning (`transferlearn.FragCastLocalWorkflow` -> `FragCastTransferLearner.fineTuneAll`):

```
MSBooster v… FragCast Local Transfer Learning
Fine-tuning the FragCast RT model                  <- one per task: RT, IM, Spec
FragCast v0.10.0                                   <- FragCast's lines, relayed: no set sizes, metrics or per-epoch lines
RT model: …
RT TL: <library>: skipped N decoys (…), training on M targets   <- FragCast's skip lines, only if any (also in-source/unlocalized)
Capping to --topk: a random sample of N of M precursors …       <- only when the library holds more than --topk
Fine-tuning: 10% (epoch 3/30), elapsed=…, eta=… … 100%          <- FragCast's progress; "100% (stopped early at epoch e/E)" when it stops early
Wrote fine-tuned model -> <path>                   <- "Wrote fine-tuned FAST model" for the fast Spec model
Fine-tuned RT model: <path> (N bytes, SHA-256 …)
--train has 0 precursor(s) FragCast can train on; …  <- FragCast's reason, when a task has nothing to train on
Skipped the IM model: …                            <- then MSBooster's line for the skipped task
Wrote fine-tuned FragCast models to <zip>
```

Local library prediction (`transferlearn.FragCastPredictor`):

```
MSBooster v… FragCast Local Library Prediction
Left out N of M precursors: …                      <- only if any (PrecursorMzRange), while writing FragCast's input
<FragCast's prediction lines, relayed>
Wrote library to <library> in Xs
```

A caller that has printed its own version line runs `MainClass.run`, not `MainClass.main`, so the
version line prints once: FragCastPredictor's pin path does this. `PredictUtils` (the AlphaPeptDeep
and prediction-server path) still calls `main`.

Add a line only if it fits one of these:

- the version line, first in every run;
- one line per step, never a "starting X" / "finished X" pair;
- progress at each 10% of a long step: FragCast's `Predicting: N%` and `Fine-tuning: N%`, and in rescoring the per-pin
  `Rescored` line. No progress bars (`ProgressReporter`) on the FragCast paths;
- result numbers, with the total time on the result line, not on a line of its own;
- automatic choices the command line does not show: `Switching to low res MS2 peak matching`, the
  fragmentation-type fallbacks (`No filter string in run.mzML. Using HCD at NCE 25`),
  `Left out N of M precursors: …`;
- warnings and errors. A warning that would fire per PSM or per precursor is counted into one line
  per file (`<pin>: N PSMs have no prediction`).

Do not log: parameters already on the command line or in the parameter file (threads, tolerances,
model directories, the feature list, the detected instrument), the FragCast command line on success,
per-pin or per-mzML sub-steps (`Processing …`, `Calculating features`, `Writing features`), paths of
intermediate files, sub-step timings, a method's bookkeeping counts (the in-source fragment
overrides), thread or memory details, debug leftovers, decoration. Delete such a line, together with
any variable, counter or helper only it used; do not hide it behind a new verbose or debug switch.

The Koina, DIA-NN, AlphaPeptDeep and prediction-server paths and the best-model search
(`MainUtils`, `printInfoHighlight`) have not been cut to these rules yet; bring a line to them when
you change it.

### FragCast's lines, relayed

`modelcallers.FragCastProcess.run` is the one place a FragCast process starts. It forces
`RUST_LOG=info`, merges stdout and stderr, and keeps every raw line in `Result.output`. When
`verbose` (every default caller), it prints each line as it arrives through `echo`, which takes off
FragCast's `[YYYY-MM-DD HH:MM:SS LEVEL] ` prefix (`LOG_PREFIX`) and prints the rest at the level
`level()` gives it:

| FragCast line | Printed with |
|---|---|
| stamped `WARN` | `printWarn` |
| stamped `ERROR`, or the unstamped `error: …` line FragCast's `main` exits with | `printError` |
| everything else: `INFO`, `DEBUG`, `TRACE`, an unstamped panic or allocation failure | `printInfo` |

The parsers read the raw `Result.output`, not the echo, so changing `echo` cannot break them. A
failed prediction ends with one line, `FragCast exited with code N: <command>[ - <diagnosis>]`
(`FragCastModelCaller.failure`), after a quiet call's last 10 lines; the command line is printed only
there.

### Lines other programs parse

MSBooster's own lines: nobody parses them. FragPipe copies the console as it is and reads only the
exit code. The one exception is `Job ID: <id>`, printed by the prediction-server path
(`PredictUtils`, `Trainer`): FragPipe's `ProcessBuilderInfo` reads it on its prediction and training
steps so Stop can cancel the server job. Never print a `Job ID:` line anywhere else.

FragCast lines MSBooster parses. FragCast must keep their wording and field order (its own
`CLAUDE.md` lists them too):

| FragCast line | Parser |
|---|---|
| `Wrote fine-tuned model -> <path>`, `Wrote fine-tuned FAST model -> <path>` (without one, the fine-tuned model is discarded; an older FragCast's `Wrote fine-tuned model (de-normalized to physical units, mu=… sd=…) -> <path>` is read too) | `FragCastFineTuneOutcome.parse` (`EXPORT`) |
| `error: --custom-mods: <reason>` | `FragCastFineTuneOutcome` (`CUSTOM_MODS_REFUSED`), `FragCastProcess` (`CUSTOM_MODS_REFUSAL`) |
| Rust's `memory allocation of … failed` | `FragCastProcess.Result.diagnosis` |
| `Projected ~N rows; streaming in chunks of …` | not parsed; `diagnosis`'s out-of-memory advice points users at it |
| Exit codes 0, 1, 3 (3 = nothing to train on; 1 also when FragCast refuses to write an RT or IM model whose label mean is not finite or whose sd is no larger than its floor: no training labels, or all of them the same) | `FragCastFineTuneOutcome` (`EXIT_NO_TRAINING_DATA`, `unusableReason`) |
| The env_logger prefix, `^\[\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} (TRACE\|DEBUG\|INFO\|WARN\|ERROR)]\s?(.*)$` | `FragCastProcess.LOG_PREFIX`, `level()` |
