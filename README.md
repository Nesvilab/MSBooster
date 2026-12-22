# MSBooster
Last updated: 11/17/2026

## Overview
MSBooster is a tool for incorporating spectral libary predictions into peptide-spectrum match (PSM) 
rescoring in bottom-up tandem liquid chromatography mass spectrometry proteomics data. It is roughly
broken into 4 steps:
1. Peptide extraction from PSMs in search results, and formatting for machine/deep learning (ML/DL) 
predictors' input files
2. Calling the prediction model(s) and saving the output
3. Feature calculation
4. Addition of new features to the search results file

MSBooster is compatible with many types of database searches, including HLA immunopeptidomics, DDA and
DIA, and single cell proteomics. It is incorporated into [FragPipe](https://fragpipe.nesvilab.org/) 
and is included in many of its workflows. MSBooster was developed with other FragPipe tools in mind, 
such as FragViz.

![Alt text](README_imgs/manuscript1_workflow.png)

## Calculated features
Listed here are definitions of the default calculated features. An exhaustive list of all possible features is coming:
- Unweighted spectral entropy: requires fragment ion intensity
  vectors to sum to 1. p stands for predicted fragment, P for predicted
  intensity vector, m for matched experimental fragment, and M for matched
  experimental intensity vector. By default, the top 20 highest predicted intensity
  fragments are used.
  $$1 - \frac{2S_{PM} - S_P - S_M}{\ln 4}$$
where entropy
$$S = -\sum_{i=1}^{n} f_i \ln f_i$$
and $S_{PM}$ is the sum of predicted and matched vectors $S_P$ and $S_M$ divided by 2
- Weighted spectral entropy: The unweighted spectral entropy score is biased towards higher scores for shorter peptides.
We combat this by normalizing the unweighted score with the square root of the predicted intensity vector entropy
  $$W = U\sqrt{S_P}$$
where W is the weighted score, U the unweighted score
- Hypergeometric probability:
  ![Alt text](README_imgs/hypergeometric.png)
- Intersection: of the top 20 highest intensity annotate peaks in the experimental spectrum (by default, b and y ions), how many of
them are in the top 20 highest predicted intensity fragments?
- Top 6 matched intensity: Set all experimental fragment intensities to their natural logs. Of the top 6 highest intensity
 predicted fragments, take their sum and divide it by the sum of intensities of all experimental peaks 
**with intensities greater than the mean fragment intensity in the spectrum**
- Delta RT loess: after performing RT calibration between the predicted and experimental units (process described in
MSBooster paper), calculate the difference between the calibrated predicted RT of the peptide and the MS2 scan RT. The
score is reported in predicted RT units
- Delta RT loess real: similar idea to delta RT loess, but calibration is performed from predicted to experimental time
scales, and the score is reported in minutes
- Delta IM loess: similar idea to delta RT loess. A separate calibration is done per charge state
- Ion mobility: experimental ion mobility. This is independent of the predicted IM

## Accepted inputs and models
MSBooster is equipped to handle multiple input file formats and models:

| Mass spectrometer output |
| --- |
| .mzML |
| .mgf |

An MGF spectrum is numbered as MSFragger numbers it, so that it matches the pin's ScanNr: by N in a TITLE that
starts with `Cmpd N` (Bruker), else by the third `.`-separated field of the TITLE (`run.scan.scan.charge`, as
ProteoWizard writes it); a spectrum whose TITLE holds neither stops the run with an error.

| PSM file |
| --- |
| .pin |
| .pepXML (in progress) |

| Prediction model                                                      |
|----------------------------------------------------------------------|
| FragCast (local, CPU only; RT, ion mobility and MS/MS at once)        |
| FragCast-Fast (as above, ~5x cheaper MS/MS at ~0.01-0.02 lower cosine) |
| [DIA-NN](https://github.com/vdemichev/DiaNN)                          |
| [Koina models](Koina.md)                                              |

Only FragCast can be fine-tuned on your own data; see
[Local transfer learning](#local-transfer-learning-fragcast).

## Installation and running guide
### In FragPipe
MSBooster can be run in Windows and Linux systems. If using FragPipe, no other installation steps are
needed besides installing FragPipe. MSBooster is located in the "Validation" tab, in the "Rescoring using deep
learning prediction" box. Check "Run MSBooster" to run it; it requires "Run Percolator" in the PSM validation panel.
FragPipe always calculates retention time and MS/MS spectral features, and ion mobility features for timsTOF data
(`.d` files, or the mzML diaTracer writes from them). The panel chooses what predicts them:
 - **Model**: `FragCast`, which ships with FragPipe and runs on your computer's CPU; `Custom`, a model you
   fine-tuned in the "Transfer Learning" tab, given as one zip file in "Model file"; or `Koina`, which sends the
   peptide sequences to a Koina server. The "Custom model" and "Koina" boxes are greyed out unless that model is
   chosen.
 - **Fragmentation type**: the fragmentation type of the MS/MS spectra, for every model. `auto` reads it from the
   first spectrum's filter string.
 - **Koina server URL**, **RT model**, **MS2 model** and **IM model (timsTOF only)**: for `Koina`, the server to send
   the peptides to, and one Koina model for each property. The tooltip of each model lists the mods it is sent and
   the peptides it takes. See [Using Koina with MSBooster](Koina.md#fragpipe-gui).

Please refer to the [FragPipe](https://fragpipe.nesvilab.org/) documentation for how to run an analysis.

### On the command line
If using standalone MSBooster to run in the command line, please download the latest jar file from 
Releases. MSBooster needs Java 17 or higher. A prediction model is also needed, and two of them run
locally:

 - **FragCast**, a single executable that predicts retention time, ion mobility and MS/MS in one
   pass, on the CPU. Nothing else to install. Select it with
   `spectraModel`/`rtModel`/`imModel = FragCast` and point the `FragCast` parameter at the executable.
 - **[DIA-NN](https://github.com/vdemichev/DiaNN)**, which is what MSBooster uses when no model is
   named. Install it and take note of the path to the executable (ex. DiaNN.exe for Windows,
   diann-1.8.1.8 for Linux).

[Koina models](Koina.md) are the third option, and are served over the network rather than locally.

You can run MSBooster using a command similar to the following: 

    java -jar MSBooster-1.18.2.jar --paramsList msbooster_params.txt
    
The minimum parameters needing to be passed are:

    - DiaNN (String): path to the DIA-NN executable, which is what runs when no model is named;
      or FragCast (String): path to the FragCast executable, alongside
      spectraModel/rtModel/imModel = FragCast
    - mzmlDirectory (String): path to mzML/mgf files. Accepts multiple space-separated folder and files
    - pinPepXMLDirectory (String): path to pin files. Accepts multiple space-separated folder and files.
      If using in FragPipe, place the pin and pepXML files in the same folder

While you can individually pass these parameters, it is easier to place one 
on each line of the paramsList file. Please refer to [msbooster_params.txt](msbooster_params.txt)
for a template.


## Optional parameters
The parameters below are for general use. Koina-specific parameters are in [the Koina documentation](Koina.md#command-line)
<details>
<summary>General input/output and processing</summary>
<ul>
  <li><code>paramsList (String)</code>: location to text file containing parameters for this run
  <li><code>fragger (String)</code>: file path of fragger.params file from the MSFragger run. MSBooster will read in multiple parameters
and adjust internal parameters based on them, such as fragment mass error tolerance and mass offsets
  <li><code>outputDirectory (String)</code>: where to output the new files
  <li><code>editedPin (String)</code>: MSBooster will name the new file based on the ones provided. For example, A.pin will have a counterpart 
called A_edited.pin. To change from the default of "edited", provide a new string here
  <li><code>renamePin (int)</code>: whether to generate a new pin file or rewrite the old one. Default here is 1, which will not overwrite. 
Setting this to 0 will overwrite the old pin file
  <li><code>deletePreds (boolean)</code>: whether to delete the files storing model predictions after finishing a succesful run. By default, set
to false. Set to true if you wish to delete these
  <li><code>loadingPercent (int)</code>: how often to report progress on tasks using a progress reporter. By default, set to 10, meaning an 
update will be printed every 10%. 
  <li><code>numThreads (int)</code>: number of threads to use. By default set to 0, which uses all available threads minus 1
  <li><code>splitPredInputFile (int)</code>: only used when DIA-NN predictions fail due to an out of memory error (137). By default, set
to 1, but you can increase this to specify how many smaller files the DIA-NN input file should be broken up into. Each
file will then be predicted sequentially, easy the memory burden
  <li><code>plotExtension (String)</code>: what file format plots should be in. png by default, and pdf is also allowed
  <li><code>features (String)</code>: list of features to be calculated. Case-sensitive, comm-separated without spaces in between.
Default is <code>unweightedSpectralEntropy,weightedSpectralEntropy,hypergeometricProbability,intersection,
top6matchedIntensity,deltaRTLOESS,deltaRTLOESSreal,deltaIMLOESS,ionmobility</code>
</ul>
</details>

<details>
<summary>Enabling, specifying, and loading predictions</summary>
<ul>
  <li><code>spectraPredFile (String)</code>: if you are reusing old spectral predictions (e.g. from DIA-NN or Koina), you can specify the file
location here
  <li><code>RTPredFile (String)</code>: same as spectraPredFile, but for RT predictions
  <li><code>IMPredFile (String)</code>: same as spectraPredFile, but for IM predictions
  <li><code>spectraModel (String)</code>: which spectral prediction model to use
  <li><code>rtModel (String)</code>: same as spectraModel, but for RT
  <li><code>imModel (String)</code>: same as spectraModel, but for IM
  <li><code>useSpectra (boolean)</code>: whether to use spectral prediction-based features. Set to true by default
  <li><code>useRT (boolean)</code>: whether to use RT prediction-based features. Set to true by default
  <li><code>useIM (boolean)</code>: whether to use IM prediction-based features. Set to false by default
</ul>
</details>

<details>
<summary>FragCast (local RT/IM/MS2 predictor)</summary>
<ul>
  <li><code>FragCast (String)</code>: path to the FragCast executable. Required whenever
<code>spectraModel</code>, <code>rtModel</code> or <code>imModel</code> is <code>FragCast</code> or
<code>FragCast-Fast</code>
  <li><code>FragCastLicense (String)</code>: license file for a commercial FragCast build, passed to
every FragCast call (prediction and fine-tuning) as <code>--license</code>. Empty by default, in which
case no flag is passed and a commercial FragCast looks for a <code>license*.dat</code> under its own
folder. An academic FragCast needs no license
  <li><code>FragCastModelDir (String)</code>: directory holding the pretrained
<code>FragCast-{RT,IM,Spec}.onnx</code> weights, plus <code>FragCast-Spec-Fast.onnx</code> for the
<code>FragCast-Fast</code> model. Empty by default, in which case the directory is resolved from the
executable's own location
  <li><code>fragCastTopN (int)</code>: keep this many predicted fragments per precursor, by intensity
(default 20)
  <li><code>fragCastMinFragMz (double)</code>: drop predicted fragments below this m/z (default 200.0)
  <li><code>fragCastMinRelIntensity (double)</code>: drop predicted fragments below this relative
intensity (default 0.01)
  <li><code>fragCastMinFragSize (int)</code>: minimum fragment length in residues (default 2)
  <li><code>FragCastModelZip (String)</code>: a fine-tuned model bundle to predict with, as written by
<code>transferlearn.FragCastLocalWorkflow</code>. It is unpacked once at startup, after which it
supplies whichever of the three parameters below was left empty
  <li><code>FragCastRtOnnx (String)</code>, <code>FragCastImOnnx (String)</code>,
<code>FragCastSpecOnnx (String)</code>: individual weights files, one per property, for predicting with
a model that was never bundled. Anything named here wins over <code>FragCastModelZip</code>, and the
run says so rather than overriding it quietly. <code>FragCastSpecOnnx</code> supersedes the
<code>FragCast-Fast</code> model: an ONNX declares its own architecture, so the weights file is what
decides which MS2 model runs
  <li><code>FragCastFineTuneCmdOpts (String)</code>: FragCast flags of your own, added after every flag
MSBooster passes to each of the <code>rt</code>, <code>im</code> and <code>spec</code> fine-tunes of
<code>transferlearn.FragCastLocalWorkflow</code> (see
<a href="#local-transfer-learning-fragcast">Local transfer learning</a>). Empty by default, which passes
nothing
  <li><code>FragCastLibraryCmdOpts (String)</code>: FragCast flags of your own, added after every flag
MSBooster passes to the library <code>transferlearn.FragCastPredictor</code> builds (see
<a href="#predicting-a-library-locally">Predicting a library, locally</a>). Rescoring never gets them.
Empty by default, which passes nothing
  <li><code>FragCastMinSiteProb (double)</code>: leave out of each of the fine-tunes of
<code>transferlearn.FragCastLocalWorkflow</code> every precursor with a site localized below this
probability (<code>Localization</code> in FragSpecLib's
<code>library.parquet</code>; a site counts as localized at or above it), passed to FragCast as
<code>--min-site-prob</code> when above 0. Within [0, 1]; 0 by default, which leaves nothing out
  <li><code>FragCastCustomMods (String)</code>: modifications outside UniMod, in the format of
FragPipe's Custom modifications field: <code>;</code>-separated entries, each
<code>name@site,composition,loss_composition,mass</code> with the loss left blank when there is none,
as in <code>BiotinTagL@C,C(21)H(33)N(7)O(3)S(1),,463.23657</code>. A site may list several residues
(<code>SEE-CITE@STY</code>), <code>*</code> means any of the 20 residues and <code>n</code> and
<code>c</code> the peptide termini; FragCast, MSBooster, FPOP-Reporter, the prediction server and
FragPipe read this syntax the same way and refuse the same mistakes, a site of any other character, an
entry with no name and a <code>name@site</code> defined twice with different values among them. The
<code>--custom-mods</code> flag writes one row per site to the file MSBooster's modification tables and
the prediction server read. Passed, trimmed, to every FragCast
call - the library prediction, rescoring and each fine-tune - as <code>--custom-mods</code>, after
MSBooster's own flags and before your own options. FragCast resolves a modification's mass against
these entries first, those the models it loads carry second and its UniMod table last; a residue whose
mass none of them knows is predicted as if it were unmodified, its mass still counting for m/z, and its
precursors are left out of a fine-tune. A fine-tune is where the entries are needed: FragCast 0.11.0 or
newer stores them in each model it exports (ONNX metadata, <code>custom_mods</code>) and registers them
itself when it loads that model, so rescoring and library prediction with a fine-tuned model need none,
and FragPipe hands them to FragCast for a fine-tune only. A model an older FragCast fine-tuned carries
none, and still needs them. FragCast reads the string, so what a composition may contain is FragCast's
to say. The <code>--custom-mods</code> flag of <code>transferlearn.FragCastPredictor</code> and
<code>transferlearn.FragCastLocalWorkflow</code> sets it and wins over this parameter; a rescoring run
takes it from here. A <code>#</code> cannot be part of it, since it starts a comment in the parameter
file. Empty by default, which passes nothing
</ul>
</details>

MSBooster names the charge of every precursor it sends to FragCast, so a predicted library holds
exactly the precursors the search found rather than every peptide at every charge in a range. Charges
outside 1-6 cannot be represented by FragCast's models at all, and naming one is a hard error that
fails the whole prediction - so those PSMs are counted, reported, and left out, the same way
MSBooster handles every other model's limits.

<details>
<summary>MS/MS spectral processing</summary>
<ul>
  <li><code>ppmTolerance (float)</code>: fragment error ppm tolerance (default 20ppm)
  <li><code>matchWithDaltons (boolean)</code>: whether to match predicted and observed fragments in Daltons (default false)
  <li><code>DaTolerance (float)</code>: how many daltons around the predicted peak to look for experimental peak (default 0.05)
  <li><code>useTopFragments (boolean)</code>: whether to filter spectral prediction to the N highest intensity peaks (default true)
  <li><code>topFragments (int)</code>: up to how many predicted fragments should be used for feature calculation (default 20). Only 
applied if useTopFragments is true
  <li><code>useBasePeak (boolean)</code>: whether a lower limit should be applied to MS2 predictions to only use fragments with higher
intensity (default true)
  <li><code>percentBasePeak (float)</code>: percent at which fragment with intensity of some percent of base peak intensity is included
in similarity calculation. Only applied if useBasePeak is true (default 1)
</ul>
</details>

<details>
<summary>RT/IM prediction</summary>
<ul>
  <li><code>loessEscoreCutoff (float)</code>: expectation value cutoff used for first pass at collecting PSMs for RT/IM calibration.
Default is 10^-3.5, or approximately 0.000316
  <li><code>rtLoessRegressionSize (int)</code>: maximum number of PSMs used for RT LOESS calibration (default 5000)
  <li><code>imLoessRegressionSize (int)</code>: same as rtLoessRegressionSize but for IM (default 1000)
  <li><code>minLoessRegressionSize (int)</code>: minimum number of PSMs needed to attempt LOESS RT/IM calibration (default 100). If fewer than
this number of PSMs are available, linear regression is used instead
  <li><code>minLinearRegressionSize (int)</code>: minimum number of PSMs needed to attempt linear regression RT/IM calibration (default 10).
If fewer than this number of PSMs are available, no calibration is attempted
  <li><code>loessBandwidth (String)</code>: list of bandwidths to try for RT/IM LOESS calibration (default 0.01,0.05,0.1,0.2). This must
be comma-separated with no spaces in between
  <li><code>regressionSplits (int)</code>: number of cross validations used for RT/IM LOESS calibration (default 5)
  <li><code>massesForLoessCalibration (String)</code>: masses for mass shifts that should be fit to their own calibration curves. List
is comma-separated with no spaces in between. The masses should be written to the same number of digits as in the PIN file
  <li><code>loessScatterOpacity (float)</code>: opacity of scatter plots in LOESS calibration figures, from 0 to 1 (default 0.35)
</ul>
</details>

## Local transfer learning (FragCast)

MSBooster can fine-tune the FragCast prediction models on your own data, on the CPU of the machine it
is already running on. Nothing is uploaded: no server, no URL, no API key, no queue. This is an
alternative to the server-based transfer learning in `transferlearn.SecondPassWorkflow`, which
remains unchanged.

What it learns from is a spectral library you supply, as `.tsv`, `.csv` or `.parquet`, passed to
FragCast as it stands. Its headers must be the ones FragCast's fine-tune reads:
`ModifiedPeptideSequence` and
`PrecursorCharge` are required, and `NormalizedRetentionTime`, `PrecursorIonMobility` and
`LibraryIntensity` + `FragmentType`/`FragmentCharge`/`FragmentSeriesNumber` supply the `rt`, `im` and
`spec` targets. A FragCast-predicted or FragPipe/EasyPQP library already uses these names; a DIA-NN or
Spectronaut export may not, and its headers have to be **renamed rather than guessed at** - a column
called `RT` may hold gradient minutes where `NormalizedRetentionTime` holds an index, and training on
the wrong one produces a model that is confidently wrong. A missing required column is reported by
name; a missing target column is reported as the reason that task was skipped.

Fine-tuning is its own run. It reads the library, trains each task FragCast can serve, and writes
one zip holding every model it produced:

```
java -cp MSBooster.jar transferlearn.FragCastLocalWorkflow --paramsList msbooster_params.txt --library library.tsv
```

Its last line, `Wrote fine-tuned FragCast models to <zip>`, names that zip. Rescoring with it is a
separate run, given it as `FragCastModelZip`; FragPipe queues the two as the separate steps they
are. `--output-dir` chooses where the zip is written and `--basename` its stem; `--custom-mods` names modifications outside UniMod, in
the format of FragPipe's Custom modifications field, so that FragCast resolves them instead of
dropping the precursors carrying them. Every task is handed them as FragCast's own `--custom-mods`,
and the flag wins over a `FragCastCustomMods` line in the parameter file. FragCast 0.11.0 or newer
stores them in each model it exports and registers them again whenever it loads that model, so a
rescoring run or a library predicted with the zip needs neither `FragCastCustomMods` nor
`--custom-mods`: the model reads its own modifications. A model an older FragCast fine-tuned
carries none, so a rescoring run with it, which has no `--custom-mods` flag, has to be given the
same modifications as `FragCastCustomMods`, or the model that learned them is handed those
residues as unmodified.

MSBooster adds no hyperparameters of its own (see the caveats below). FragCast flags of your own go in
`FragCastFineTuneCmdOpts`, for example `FragCastFineTuneCmdOpts = --epochs 20 --patience 5`. They are
added after every flag MSBooster passes - `--task`, `--train`, `--onnx`, `--save-onnx`, `--threads`,
`--decoy-prefix`, `--min-site-prob` when the parameter below asks for it, `--custom-mods` when custom modifications are named, and `--license` - and FragCast takes
the last value of a flag given twice, so a flag named
there overrides MSBooster's. Nothing is checked or filtered. The same options go to each of the three
tasks, so name only flags all three accept: `--fast`, for one, is refused by `rt` and `im`. Whitespace
separates arguments, and `"..."` or `'...'` keeps spaces inside one; there is no escape character, so
a backslash is just a backslash, and a `#` cannot be part of a value because it starts a comment in
the parameter file. `fragcast --help` lists the flags and their defaults. The command each task runs
is not printed.

Each of the three tasks leaves out the decoys. MSBooster passes the parameter file's `decoyPrefix`
(`rev_` by default) as `--decoy-prefix`, and FragCast leaves out every precursor whose `ProteinId`
entries, separated by `;`, all start with it, because a decoy's measured values belong to whatever
target peptide really produced them. FragCast says how many it left out. An empty `decoyPrefix`
leaves none out. The fine-tune reads no `fragger.params`, so `decoyPrefix` is not filled from
`fragger` there: set it in the parameter file to the search's decoy tag. FragPipe writes its own
decoy tag there for every fine-tune it runs locally.

A library FragSpecLib wrote as `library.parquet` flags two kinds of precursor whose measured values
may belong to another peptide: in-source fragments, which elute with their parent peptide, and
precursors whose modification site PTMProphet did not localize. FragCast leaves out the first from
each of the three tasks by itself. A `FragCastMinSiteProb` above 0 leaves out every precursor with a
site localized below it (a site counts as localized at or above it), from each of the three tasks;
FragPipe sets it from its Transfer Learning panel when it fine-tunes. It is off by default, and needs
FragCast 0.5.0 or newer. FragCast says how many precursors it left out, and trains on a library
without the `Localization` column unfiltered, with a warning. It is MSBooster's parameter rather than
an option of your own, so a task that fails with it set still costs only that task, and a
`FragCastMinSiteProb` outside [0, 1] stops the run before any task starts.

Each task starts with `Fine-tuning the FragCast RT model` (or `IM`, `Spec`), and FragCast's own
lines follow, relayed as it prints them: its version, the weights it starts from (`RT model: ...`),
what it left out of training (how many decoys, in-source fragments and poorly localized precursors
it skipped, and `Capping to --topk: a random sample of N of M precursors ...` when the library holds
more precursors than FragCast's `--topk`, 50000 unless you set it), any warnings, and the model it
wrote (`Wrote fine-tuned model -> <path>`, then `Fine-tuned RT model: <path> (N bytes, SHA-256
...)`). Its progress is FragCast's `Fine-tuning: N% (epoch e/E), elapsed=..., eta=...` at each 10%
of the planned epochs (`Fine-tuning: 100% (stopped early at epoch e/E)` when it stops early); it
prints no training or holdout sizes or accuracy figures. When a
task has nothing to learn from, FragCast says so first (`--train has 0 precursor(s) FragCast can
train on; ...`), and MSBooster then skips the task with a line of its own, for example `Skipped the
IM model: fewer than 2 precursors in the library have an ion mobility FragCast can train on`.

Your library is only ever read, and nothing is written beside it. Peptides FragCast cannot represent
as written - a residue outside its alphabet, a length past 64, a charge outside 1-6, a delta mass it
cannot resolve - are refused by FragCast itself, which reports how many it refused rather than
training on them. One library is all that is needed: FragCast holds out its own slice of it for model
selection, so there is no second library to supply.

The zip is what you keep, copy, or hand to FragPipe's MSBooster panel as a **Custom** model. Its
path is deliberately not written back into your parameter file, so a rerun never quietly adapts a
model on top of a previous adaptation. The loose ONNX files the fine-tune wrote are removed once the
zip holds them; if the zip could not be written they are kept, and the warning names the folder
that holds them.

### Predicting a library, locally

Rescoring a search with the fine-tuned model needs nothing but `FragCastModelZip` in the parameter
file: a model FragCast 0.11.0 or newer fine-tuned carries the modifications outside UniMod it learned,
so `FragCastCustomMods` is needed only with a model from an older FragCast. Predicting a whole
spectral library from it is a separate entry point,
`transferlearn.FragCastPredictor` - the local counterpart to the server-based
`transferlearn.Predictor`, taking the same flags:

```
java -cp MSBooster.jar transferlearn.FragCastPredictor --paramsList msbooster_params.txt \
     --model FragCast-finetuned.zip --peptide-list-to-predict peptide_list.parquet \
     --fasta proteome.fasta --output-format librarytsv --basename fragpipe-predicted-library \
     --meta fragcast.meta
```

The peptides come from `--peptide-list-to-predict`, or from this run's own pin files when that flag
is absent. `--output-format` takes `parquet` or `librarytsv`; `librarytsv` needs `--fasta`. The
library's `ProteinId`, `GeneName`, `AllMappedProteins` and `AllMappedGenes` are named from each
protein's full header in `--fasta`, by the rules Philosopher names `psm.tsv`'s proteins and genes by,
plus one of its own: any `x|ACC|NAME` first word is read as UniProt's. A protein whose header names no
gene is named by its Protein ID, and a decoy the FASTA lacks by its target, with the decoy prefix
added. FragCast names its library itself and is handed `--fasta` for it; the prediction server's
library, whose ProteinId is each protein's second `|` field and which names no gene, is renamed from
the proteins it was sent. Without `--fasta`, each protein is named from its label alone. `--model` is optional,
and without it the pretrained weights predict. `--min-charge`/`--max-charge` expand only those
peptide-list rows that do not already name a charge. `--min-precursor-mz`/`--max-precursor-mz` (each
optional, no limit by default) leave out every precursor of the peptide list whose m/z is outside the
range, both ends included, whether its charge is the one the list names or one the charge range
gives it; a line says how many were left out. They need `--peptide-list-to-predict`: without it the
precursors are the search's own. Both predictors expand the peptide list into precursors themselves,
so the prediction server is sent every precursor with its charge. `--custom-mods` names modifications
outside UniMod, in the format of FragPipe's Custom modifications field. `transferlearn.Predictor`
needs it whenever the peptides carry one: MSBooster maps every mass before uploading, and stops on a
mass it does not know. `transferlearn.FragCastPredictor` hands it to FragCast as its own
`--custom-mods`, and the flag wins over a `FragCastCustomMods` line in the parameter file, but it is
optional there: FragCast 0.11.0 or newer reads the modifications a fine-tuned `--model` learned from
the model itself, and without it the pretrained weights predict a mass outside UniMod as unmodified,
its mass still counting for m/z. FragPipe passes it to `transferlearn.Predictor` and to fine-tuning
only.

FragCast flags of your own go in `FragCastLibraryCmdOpts` - `--max-memory` or `--write-chunk-size`
to bound the memory a large library takes, say, or `--no-im` for data without ion mobility. They are
added after every flag MSBooster passes, `--meta` included, so a flag named there overrides
MSBooster's, and they are split by the same rules as `FragCastFineTuneCmdOpts`. Rescoring never gets
them. Nothing is checked or filtered, so leave `--in`, `--out`, `--format` and `--meta` alone:
MSBooster reads the library from where it asked FragCast to write it, and FragCast refuses a second
`--meta`.

What a library records about itself - above all the enzyme its peptides were digested with, which
FragDIA reads from the Parquet footer because it takes no digestion flags of its own - comes from a
text file named with `--meta`, which both predictors take, as every library builder does. FragPipe
writes it as `fragcast.meta` in the transfer-learning output directory:

```
# Library footer, written by FragPipe
search_enzyme_name_1 = stricttrypsin
search_enzyme_cut_1 = KR
search_enzyme_nocut_1 = @
search_enzyme_sense_1 = C
num_enzyme_termini = 2
clip_nTerm_M = 1
database_name = C:\fasta\human.fasta
```

Every pair is written into the Parquet library's footer as it stands, in the file's order. MSBooster
knows no key names and checks no values: the keys above are the ones FragPipe writes and FragDIA
reads, and checking them is FragDIA's business. The file is read by these rules, the same in every
builder:

 - UTF-8, and a file that is not is an error. One leading byte order mark is skipped.
 - Lines end at `\n`. Each is trimmed of spaces, tabs and carriage returns at both ends (exactly
   those, so `\r\n` lines read like `\n` ones), and a line that is then empty or starts with `#` is
   skipped. There are no inline comments: a `#` anywhere else is part of the key or the value, as it
   can be in a FASTA path.
 - Every other line is `key = value`, split at its first `=`, so a value may contain `=`. Key and
   value are trimmed the same way. An empty value is recorded as an empty string.
 - A line with no `=`, an empty key, or a key given twice is an error naming the file and the line;
   so is a file that cannot be read, and an empty `--meta`. `--meta` may be given only once.
 - Without `--meta`, or with a file that holds no pairs, the library has no footer.

The file is read before anything is predicted, so a bad one stops the run at once.
`transferlearn.FragCastPredictor` hands the path to FragCast, which writes the footer;
`transferlearn.Predictor` writes it itself, since the prediction server is told nothing about it -
which costs one more pass over a Parquet library the server returned, and over each of its shards
when they are not merged. A library.tsv or MGF has no footer, and `--meta` is then ignored with a log
line; `transferlearn.FragCastPredictor`'s library.tsv is written beside the Parquet library FragCast
predicted, which records it. What the footer says about the FASTA comes from the meta file, not from
`--fasta`.

MSBooster writes a footer with DuckDB - always for `transferlearn.Predictor`, and for
`transferlearn.FragCastPredictor` when a library from an older FragCast has to be converted - and
DuckDB cannot record two things the format allows: two keys that differ only in the case of ASCII
letters (`database_name` and `Database_Name`), which it takes for one key, and a key holding U+0000.
So both predictors refuse such a file before predicting anything, naming the file and the line,
whenever they may write the footer (`transferlearn.Predictor` for Parquet output only). FragCast and
FragSpecLib record both, and FragPipe writes neither.

Two things differ from the server predictor, and both come from FragCast rather than from MSBooster.
There is no `mgf` output: FragCast writes TSV and Parquet only, and the MGF a prediction server
returns is written by that server. And there is no per-property flag: one FragCast run predicts
retention time, ion mobility and MS/MS together, and all three are kept.

Costs and caveats worth knowing:

 - The MS2 fine-tune is by far the slowest of the three tasks.
 - Every task is trained, and a task is skipped when the library carries no measurement for it - so
   a library with no ion-mobility column simply skips ion mobility, and says so.
 - Fine-tuning benefits from data, and nothing here rules on whether it got enough: FragCast selects
   the best epoch against its own held-out slice, and whatever it then exports goes into the zip -
   MSBooster never withholds a model the user asked for.
 - **How the fine-tune runs is FragCast's decision or yours, not MSBooster's.** Epochs, learning
   rate, batch size, warmup, training depth, seed and the held-out fraction are not MSBooster
   parameters: MSBooster omits those flags entirely, so each task trains the way the executable
   considers right for it and the tuned values move with FragCast rather than being frozen at
   whatever this integration was written against. To change one, pass FragCast's own flag in
   `FragCastFineTuneCmdOpts`; MSBooster still sets no default of its own, and checks only that a
   model was actually written.
 - Both MS2 models fine-tune, the `FragCast-Fast` one through FragCast's CPU BPTT backward. Which
   of the two a fine-tune starts from follows the `spectraModel` in your parameter file, so it
   patches the weights you actually predict with. Predicting with the result names those weights
   rather than passing `--fast`: an ONNX declares its own architecture, so a fine-tuned fast model
   still runs fast.
 - A task that fails costs only that task. Fine-tuning is its own run and rescores nothing, so a
   task that cannot be trained - no ion mobility in the library, a FragCast error, no weights file
   written - is reported and skipped, and the zip holds whatever the other tasks produced. A run in
   which every task was skipped writes no zip and says so, leaving the pretrained models in place.
 - The exception is a run with `FragCastFineTuneCmdOpts` set. Its options are then the likeliest
   cause of a failure, and every task is handed the same ones, so a task that fails or writes no
   weights file stops the run with exit code 1 and a message naming them, rather than letting it end
   in success without the training you asked for. A library with nothing to train a task on is
   still skipped.
 - The other exception is a task in which FragCast refuses the custom modifications
   (`--custom-mods`, or `FragCastCustomMods`). FragCast reads them before anything else and every
   task is handed the same ones, so the run stops with exit code 1 and repeats FragCast's reason,
   which names the entry it could not read. Any other failure with custom modifications named costs
   only that task.

Three things about the method are worth understanding before relying on it:

 - **Where your library came from decides whether the FDR stays honest.** A library built from the
   very run you are rescoring is made of confident target identifications; decoys are not in it. A
   model that fits those targets better than it fits decoys separates the two more sharply for
   reasons unrelated to the peptides being real, which can make the target-decoy FDR estimate
   optimistic. The held-out split keeps *eval* peptides out of training, but the rescoring pass still
   scores peptides that were trained on. Fine-tuning on a library from a different dataset - or from
   an earlier experiment on the same instrument and protocol - avoids this entirely, and is the safer
   default.
 - **The retention times in your library are trained on as they stand.** MSBooster does not rescale
   the `NormalizedRetentionTime` column, so a library holding gradient minutes teaches the model to
   predict that gradient's minutes rather than an index meaning the same thing in every run. Nothing
   downstream will catch that for you - train on a library whose retention times are already indexed
   (iRT), as DIA-NN, Spectronaut and FragCast libraries are.
 - **Nothing here measures identifications.** Every model FragCast exports is used. FragCast picks
   its best epoch by how well it predicts held-out peptides, which is a good proxy for better
   rescoring but not a guarantee of it. The honest check is to compare identifications at your FDR
   threshold with and without the fine-tuned model.

How the fine-tune trains is not an MSBooster parameter - it is driven by the flags above, and by any
FragCast flags you add in `FragCastFineTuneCmdOpts`. The parameter file still names the FragCast
executable (`FragCast`) and, for a commercial FragCast, its license file (`FragCastLicense`), which
every fine-tune task is given as `--license` just as prediction is. Left empty, no flag is passed
and a commercial FragCast looks for a `license*.dat` under its own folder; an academic FragCast
needs no license. The parameters for *predicting* with what it produced (`FragCastModelZip`,
`FragCastRtOnnx` and its siblings) are documented in [msbooster_params.txt](msbooster_params.txt)
and under [Optional parameters](#optional-parameters).

## Output files
 - .pin file with new features. By default, new pin files will be produced ending in "_edited.pin". The
 default features used are "unweighted_spectral_entropy", "delta_RT_loess", and "pred_RT_real_units". If ion mobility
 features are enabled, "delta_IM_loess" and "ion_mobility" will also be included
 - spectraRT.tsv and spectraRT_full.tsv: the input file for the local prediction model. DIA-NN and
 FragCast each read their own dialect of it - FragCast takes one precursor per line as
 `peptide<TAB>charge`, so the predicted library holds exactly the precursors the search found rather
 than every peptide across a charge range
 - spectraRT.predicted.bin: a binary file with predictions from DIA-NN to be used by MSBooster for
feature calculation. FragViz reads it, with spectraRT.tsv, from the MSBooster folder of a FragPipe result for
mirror plots of experimental and predicted spectra
 - spectraRT.predicted.parquet: the same thing from FragCast, as a spectral library in Parquet. The
 name records which weights wrote it - `.fast` for the `FragCast-Fast` model, and a short `.ft-` tag
 when custom or fine-tuned weights were named - so libraries predicted under different weights never
 overwrite one another

## Graphical output files
MSBooster produces multiple graphs that can be used to further examine how your data compares to model
predictions.

- RT_calibration_curves: up to the top 5000 PSMs will be used for calibration between the 
experimental and predicted RT scales. These top PSMs are presented in the graph, not all PSMs. 
Two graphs will be produced per pin file, the first plotting predicted RT on the y axis, the second plotting calibrated RT
  (predicted RT adjusted onto the experimented scale); the second plot will have the suffix `_calibrated`
![Alt text](README_imgs/rt_calibration.png?raw=true)
![Alt text](README_imgs/calibrated_RT.png?raw=true)
- IM_calibration_curves: up to the top 1000 PSMs will be used for calibration between the
  experimental and predicted IM scales. These top PSMs are presented in the graph, not all PSMs. A separate curve
  will be learned for each charge state. The figure below is an example for charge 2 precursors
![Alt text](README_imgs/im_calibration_charge2.png?raw=true)
- score_histograms: overlayed histograms of all target and decoy PSMs for each pin file. Some 
features are plotted here on a log scale for better visualization of the bimodal distribution of
true and false positives, but the original value is what is used in the pin files, not the log-scaled
version. Shown here are histograms for the unweighted spectral entropy and delta RT scores, but similar ones are
produced for all features
![Alt text](README_imgs/entropy_hist.png?raw=true)
![Alt text](README_imgs/delta_RT_loess_hist.png?raw=true)
- cumulativeQC (summarizing all runs together): 
  - RT_regression_curves: RT curves for all runs are plotted together, making it easier to spot any outlier runs
    ![Alt text](README_imgs/RT_regression_curves.png?raw=true)
  - cumulative_absDeltaRT_trend: 5th, 50th, and 95th percentiles of deltaRT scores across the entire LC. The same top
  5000 PSMs from the RT calibration are used to calculate percentiles, and a moving average is applied for plotting the 
  trendline
    ![Alt text](README_imgs/cumulative_absDeltaRT_trend.png?raw=true)
  - cumulative_deltaRT_lineplot and cumulative_MS2_lineplot: files are sorted in order of the median delta RT (minutes)
  and spectral similarity (unweighted spectral entropy similarity) of all PSMs with evalue below the expectation value 
  cutoff. 5th, 25th, 50th, 75th, and 95th percentiles are plotted
    ![Alt text](README_imgs/cumulative_deltaRT_lineplot.png?raw=true)
    ![Alt text](README_imgs/cumulative_MS2_lineplot.png?raw=true)

## Tutorials
- Use peptide prediction models from Koina for MSBooster feature generation: https://fragpipe.nesvilab.org/docs/tutorial_koina.html
- [Reading in predictions from any model via MGF files](ReadMgfPredictions.md)
    
## How to cite
Please cite the following when using MSBooster: https://www.nature.com/articles/s41467-023-40129-9 