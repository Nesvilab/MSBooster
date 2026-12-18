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

package allconstants;

import readers.datareaders.FastaReader;
import utils.CaseInsensitiveHashSet;
import utils.FatalException;
import utils.MyFileUtils;

import java.io.File;
import java.util.HashMap;
import java.util.HashSet;
import java.util.concurrent.ConcurrentHashMap;

public class Constants implements ConstantsInterface {
    public static String versionNumber = "MSBooster v1.18.1";

    //file input
    public static String paramsList = null;
    public static String fragger = null;

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    //file locations
    //check that pinPepXMLDirectory, mzmlDirectory, spectraRTPredInput, detectPredInput,
    //      spectraRTPredFile, detectPredFile, fasta exist
    public static String pinPepXMLDirectory = null; //C:/Users/kevin/Downloads/proteomics/cptac/2021-2-21/
    public static String mzmlDirectory = null; //C:/Users/kevin/OneDriveUmich/proteomics/mzml/cptac/
    public static String outputDirectory = null; //where to write all intermediate and final files
    public static String figureDirectory = null;
    public static String JsonDirectory = null;
    public static String editedPinSuffix = "edited"; //a prefix. Default is edited_
    public static Integer renamePin = 1;
    public static String spectraRTPrefix = null;
    public static String detectPredInput = null;
    public static String spectraPredFile = null;
    public static String spectraPredFilePDV = null; //for PDV visualization
    public static String RTPredFile = null;
    public static String IMPredFile = null;
    public static String auxSpectraPredFile = null;
    public static String detectPredFile = null;
    public static Boolean deletePreds = false;
    public static Integer loadingPercent = 10;
    public static Integer numPinColumns = 75000;

    //optional file locations and parameters
    //if calculating detectFractionGreater, these are used for FastaReader class
    public static String fasta = "";
    public static String decoyPrefix = "rev_";
    public static String cutAfter = "KR";
    public static String butNotAfter = "P";
    public static Integer digestMinLength = 7;
    public static Integer digestMaxLength = 50;
    public static Float digestMinMass = 500f; //Da
    public static Float digestMaxMass = 5000f;
    public static Integer minPrecursorCharge = 1;
    public static Integer maxPrecursorCharge = 8;
    public static Integer keepDecoys = 1;

    //public static Boolean includeDecoy = false;
    private static FastaReader fastaReader = null;
    public static void setFastaReader(FastaReader f) {
        fastaReader = f;
    }
    public static FastaReader getFastaReader() {
        return fastaReader;
    }

    //locations of executables and other models
    public static Integer numThreads = Runtime.getRuntime().availableProcessors() - 1;
    public static String DiaNN = null;
    public static String FragCast = null; //path to the FragCast executable
    //License file for a commercial FragCast, handed to every FragCast call as --license. Empty passes
    //nothing, and FragCast then looks for a license*.dat under its own folder.
    public static String FragCastLicense = "";
    //optional dir with FragCast-{RT,IM,Spec}.onnx; sets FRAGCAST_MODEL_DIR. The FragCast-Fast model
    //(see FragCastModels) additionally needs FragCast-Spec-Fast.onnx there.
    public static String FragCastModelDir = "";
    public static Integer fragCastTopN = 20; //build-library: keep top-N fragments per precursor by intensity
    public static Double fragCastMinFragMz = 200.0; //build-library: drop fragments below this m/z
    public static Double fragCastMinRelIntensity = 0.01; //build-library: drop fragments below this relative intensity
    public static Integer fragCastMinFragSize = 2; //build-library: minimum fragment length in residues
    //FragCast flags of the user's own, appended after everything MSBooster passes, so FragCast's
    //last-value-wins parsing lets one override MSBooster's value. The fine-tune ones go to every
    //task of transferlearn.FragCastLocalWorkflow; the library ones go to the library
    //transferlearn.FragCastPredictor builds, and never to rescoring. Split as
    //utils.CommandLineSplitter says. Empty passes nothing.
    public static String FragCastFineTuneCmdOpts = "";
    public static String FragCastLibraryCmdOpts = "";
    //Precursors every task of transferlearn.FragCastLocalWorkflow leaves out of its training library
    //when above 0: those with a site localized below the probability, read from the Localization
    //column FragSpecLib writes to library.parquet. Passed as --min-site-prob, before
    //FragCastFineTuneCmdOpts. FragCast trains on a library without the column unfiltered, and warns.
    //FragCast leaves the in-source fragments (IsInSourceFragment 1) out of every fine-tune itself.
    public static Double FragCastMinSiteProb = 0.0; //within [0, 1]
    //Modifications outside UniMod, in the format of FragPipe's Custom modifications field:
    //';'-separated entries, each name@site,composition,loss_composition,mass (the loss may be blank).
    //Handed, trimmed and otherwise as it stands, to every FragCast call as --custom-mods: the library
    //prediction, rescoring and each fine-tune task, after MSBooster's own flags and before the user's
    //options. FragCast resolves an inline [mass] against these entries first, those the weights it
    //loads carry second and its own UniMod table last, and featurizes a residue whose mass none of
    //them knows as unmodified, its mass still counting for m/z, leaving its precursor out of
    //fine-tuning. A fine-tune is where they are needed: FragCast 0.11.0 or newer stores them in the
    //model it exports (ONNX metadata, custom_mods) and registers them itself when it loads that
    //model, so library prediction and rescoring with it need none here; a model an older FragCast
    //fine-tuned carries none. FragCast parses the string; MSBooster passes it on unread. The
    //--custom-mods flag of transferlearn.FragCastPredictor and transferlearn.FragCastLocalWorkflow
    //sets it and wins over this line; a rescoring run has no such flag and takes it from here.
    //FragPipe names them only for a fine-tune and for the server-side transferlearn.Predictor's own
    //--custom-mods. Empty passes nothing.
    public static String FragCastCustomMods = "";

    //Custom FragCast weights used for prediction (--rt-onnx/--im-onnx/--spec-onnx). Empty = the
    //pretrained weights in FragCastModelDir. A fine-tune (mainsteps.FragCastTransferLearner) writes
    //its models where its --output-dir says, and a later run points at them to rescore without
    //fine-tuning again.
    public static String FragCastRtOnnx = "";
    public static String FragCastImOnnx = "";
    public static String FragCastSpecOnnx = ""; //illegal alongside the FragCast-Fast model
    //One zip holding the RT, IM and MS2 models together, as written by a fine-tune
    //(transferlearn.fragcast.FragCastModelBundle). Unpacked once at startup, after which it supplies
    //whichever of the three parameters above was left empty; anything named there wins over it.
    public static String FragCastModelZip = "";
    public static String spectraModel = "";
    public static String rtModel = "";
    public static String imModel = "";
    public static String auxSpectraModel = "";
    public static Integer diannPeptidePredictionLimit = 2000000;
    public static Integer splitPredInputFile = 1;
    public static Boolean useKoina = false;
    public static Boolean usedKoina = false;
    public static Boolean findBestRtModel = false;
    public static Boolean findBestSpectraModel = false;
    public static Boolean findBestImModel = false;
    public static Boolean foundBest = false;
    public static String KoinaURL = ""; //https://koina.proteomicsdb.org/v2/models/ or https://koina.wilhelmlab.org:443/v2/models/
    public static String rtBestModelSearchMetric = "top";
    public static String imBestModelSearchMetric = "top";
    public static String spectraBestModelSearchMetric = "median";
    public static Integer numKoinaAttempts = 5;
    public static Integer initialKoinaMillisecondsToWaitRtIm = 30000;
    public static Integer initialKoinaMillisecondsToWaitMs2 = 60000;
    public static Integer numPSMsToCalibrate = 1000;
    public static Boolean autoSwitchFragmentation = true;

    //additional modifications
    public static String unimodObo = null;
    public static String additionalModsFile = ""; //this used in python script for common/user_defined_modifications
                                                //pass as string with semi colons separating entries
    public static Boolean predict = true;
    public static Boolean transfer = false;
    public static String AlphaPeptDeep = null; //path to exe
    public static String yaml = ""; //this used in python script for parameters
    public static Boolean modelSplit = false;
    public static Integer modelSplitNum = 2;

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    //miscellaneous inner workings
    private static HashMap<String, Integer> makeModelMaxIntensity() {
        HashMap<String, Integer> map = new HashMap<>();
        map.put("DIA-NN", 60000);
        map.put("Prosit", 1);
        map.put("alphapeptdeep", 1);
        return map;
    }
    public static HashMap<String, Integer> modelMaxIntensity = makeModelMaxIntensity();

    //these two constants are for weighted spectral similarity features, not currently supported
    public static final Integer binwidth = 1;
    public static final Integer mzFreqWindow = 1;

    public static Float ppmTolerance = 0f; //ppm tolerance of MS2 scans
    public static Float lowResppmTolerance = 300f;
    public static Float highResppmTolerance = 20f;
    public static Boolean matchWithDaltons = null;
    public static Boolean matchWithDaltonsAux = null;
    public static Boolean matchWithDaltonsDefault = null; //use during best model search
    public static Float DaTolerance = 0.05f;
    public static Boolean hasITMS = false;

    //for limiting number of fragments used
    public static Boolean useSpectra = true; //applies to aux spectra model too
    public static Boolean useTopFragments = true;
    public static Integer topFragments = 20;
    public static Integer minFragments = 2;
    public static Boolean adaptiveFragmentNum = false; //TODO: automatically find best number of fragments to use
    public static Boolean useBasePeak = true;
    public static Float percentBasePeak = 1f;
    //public static Boolean sqrtPredIntensities = false;
    //public static Float percentBasePeakExperimental = 1f;
    public static Boolean normalizeScoresByPeptideLength = false;
    //public static Well19937c rng = new Well19937c(123);
    public static Integer chromatogramWindow = 5;
    public static Integer bootstraps = 500;
    public static Double bootstrapFragmentProportion = 0.5;

    public static final Integer fineTuneSize = 100; //for generating a finetune file for pDeep3

    //these constants for RT features
    public static Boolean useRT = true;

    public static Double uniformPriorPercentile = 10d;
    public static Integer RTbinMultiplier = 1;
    public static Float RTIQR = 50f;
    public static Integer washGradientBins = 100;
    public static Double rtCutoff = Double.NaN;
    public static Boolean removeWashGradient = false;
    public static Float realMinuteFilter = 10000f;
    public static Float percentRTgradientFilter = 100f;

    //ion mobility
    public static Boolean useIM = false;
    public static Integer IMbinMultiplier = 100;
    public static final Float IMIQR = 50f;

    //LOESS
    public static Float loessEscoreCutoff = (float) Math.pow(10, -3.5); //PSMs with e score higher than this won't make it into regression modeling
    public static Integer rtLoessRegressionSize = 5000;
    public static Integer imLoessRegressionSize = 1000;
    public static Integer minLoessRegressionSize = 100;
    public static Integer minLinearRegressionSize = 10;
    //Deprecated: the calibration fitter selects its own smoothing, so these are
    //no longer read. They stay declared so an existing msbooster_params.txt or
    //FragPipe workflow that still writes them is accepted rather than rejected.
    @Deprecated
    public static String loessBandwidth = "0.01,0.05,0.1,0.2";
    @Deprecated
    public static Integer robustIters = 2;
    @Deprecated
    public static Integer regressionSplits = 5;
    public static String massesForLoessCalibration = "";
    public static String massOffsets = "";
    public static String massOffsetsDetailed = "";
    public static String massDiffToVariableMod = "0";

    //detect
    public static Boolean useDetect = false;
    public static final Float detectThreshold = 0.0000002f; //for detectability filtering
    public static final Float detectFractionGreaterNumerator = 1f;
    public static final Float detectFractionGreaterDenominator = 2f; //prior

    //peptide counts
    public static ConcurrentHashMap<String, HashSet<String>> peptideCounter = new ConcurrentHashMap<>();

    //fragmentation and instrument settings for spectral prediction models
    public static String FragmentationType = "auto";
    public static String instrument = "";
    public static Integer maxPredictedFragmentCharge = 100;
    public static Integer minPredictedFragmentNum = 0;
    public static Boolean createPredFileOnly = false;

    //fragment ion annotation
    public static Boolean useMatchedIntensities = false;
    public static Boolean usePredIntensities = false;
    public static Boolean usePeakCounts = false;
    public static Boolean useIndividualSpectralSimilarities = false;
    public static Boolean useIntensitiesDifference = false;
    public static Boolean useIntensityDistributionSimilarity = false;

    //TL libraries
    public static Boolean allowParquetMerging = false;

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    //use single string sep by comma delimiter
    //public static String features = "predRTrealUnits,unweightedSpectralEntropy,deltaRTLOESS,peptideCounts";
    public static String features = "unweightedSpectralEntropy,weightedSpectralEntropy," +
            "hypergeometricProbability,intersection,top6matchedIntensity," +
            "deltaRTLOESS,deltaRTLOESSreal";

    //don't currently support weighted similarity features
    public static final CaseInsensitiveHashSet detectFeatures = new CaseInsensitiveHashSet(
            new String[] {"detectFractionGreater", "detectability",
                    "detectSubtractMissing", "detectProtSpearmanDiff"});
    public static final CaseInsensitiveHashSet spectraRTFeatures = new CaseInsensitiveHashSet(
            new String[] {
                    "cosineSimilarity", "weightedCosineSimilarity", "spectralContrastAngle", "weightedSpectralContrastAngle",
                    "euclideanDistance", "weightedEuclideanDistance", "brayCurtis", "weightedBrayCurtis",
                    "pearsonCorr", "weightedPearsonCorr", "spearmanCorr", "dotProduct", "weightedDotProduct",
                    "unweightedSpectralEntropy", "deltaRTlinear", "deltaRTbins", "deltaRTLOESS", "RTzscore", "RTprobability",
                    "RTprobabilityUnifPrior", "deltaRTLOESSnormalized", "calibratedRT", "predictedRT", "numMatchedFragments",
                    "hypergeometricProbability", "intersection", "adjacentSimilarity", "bestScan", "bootstrapSimilarity",
                    "deltaRTLOESSreal", "predRTrealUnits", "weightedSpectralEntropy", "heuristicSpectralEntropy",
                    "top6matchedIntensity"});
    public static final CaseInsensitiveHashSet spectraFeatures = new CaseInsensitiveHashSet(
            new String[] {
                    "cosineSimilarity", "weightedCosineSimilarity", "spectralContrastAngle", "weightedSpectralContrastAngle",
                    "euclideanDistance", "weightedEuclideanDistance", "brayCurtis", "weightedBrayCurtis",
                    "unweightedSpectralEntropy", "pearsonCorr", "weightedPearsonCorr", "spearmanCorr", "dotProduct",
                    "weightedDotProduct", "numMatchedFragments", "hypergeometricProbability", "intersection",
                    "adjacentSimilarity", "bestScan", "bootstrapSimilarity", "weightedSpectralEntropy", "heuristicSpectralEntropy",
                    "top6matchedIntensity"});
    public static final CaseInsensitiveHashSet rtFeatures = new CaseInsensitiveHashSet(
            new String[] {
            "deltaRTlinear", "deltaRTbins", "deltaRTLOESS", "RTzscore", "RTprobability", "RTprobabilityUnifPrior",
            "deltaRTLOESSnormalized", "calibratedRT", "predictedRT", "deltaRTLOESSreal", "predRTrealUnits"});
    public static final CaseInsensitiveHashSet imFeatures = new CaseInsensitiveHashSet(
            new String[] {"deltaIMLOESS", "deltaIMLOESSnormalized", "IMprobabilityUnifPrior",
                    "predictedIM", "ionmobility"});

    public static HashSet<String> matchedIntensitiesFeatures = null;
    public static HashSet<String> makeMatchedIntensitiesFeatures() {
        HashSet<String> set = new HashSet<>();
        for (String s : FragmentIonConstants.fragmentIonHierarchy) {
            set.add(s + "_matched_intensity");
        }
        return set;
    }
    public static HashSet<String> peakCountsFeatures = null;
    public static HashSet<String> makePeakCountsFeatures() {
        HashSet<String> set = new HashSet<>();
        for (String s : FragmentIonConstants.fragmentIonHierarchy) {
            set.add(s + "_peak_counts");
        }
        return set;
    }
    public static HashSet<String> predIntensitiesFeatures = null;
    public static HashSet<String> makePredIntensitiesFeatures() {
        HashSet<String> set = new HashSet<>();
        for (String s : FragmentIonConstants.fragmentIonHierarchy) {
            set.add(s + "_pred_intensity");
        }
        return set;
    }
    public static HashSet<String> individualSpectralSimilaritiesFeatures = null;
    public static HashSet<String> makeIndividualSpectralSimilarities() {
        HashSet<String> set = new HashSet<>();
        for (String s : FragmentIonConstants.fragmentIonHierarchy) {
            set.add(s + "_spectral_similarity");
        }
        return set;
    }
    public static HashSet<String> intensitiesDifferenceFeatures = null;
    public static HashSet<String> makeintensitiesDifference() {
        HashSet<String> set = new HashSet<>();
        for (String s : FragmentIonConstants.fragmentIonHierarchy) {
            set.add(s + "_intensities_difference");
        }
        return set;
    }
    public static HashSet<String> allowedFeatures = null;
    public static HashSet<String> makeAllowedFeatures() {
        HashSet<String> hs = new HashSet<>();
        hs.add("");
        hs.addAll(spectraRTFeatures);
        hs.addAll(imFeatures);
        hs.addAll(matchedIntensitiesFeatures);
        hs.addAll(predIntensitiesFeatures);
        hs.addAll(peakCountsFeatures);
        hs.addAll(individualSpectralSimilaritiesFeatures);
        hs.addAll(intensitiesDifferenceFeatures);
        hs.add("intensity_distribution_similarity");
        hs.add("peptideCounts");
        return hs;
    }


    //TODO: got lazy with naming, remove this and adjust code
    public static final HashMap<String, String> camelToUnderscore = makeCamelToUnderscore();
    private static HashMap<String, String> makeCamelToUnderscore() {
        HashMap<String, String> map = new HashMap<>();
        map.put("cosineSimilarity", "cosine_similarity");
        map.put("spectralContrastAngle", "spectral_contrast_angle");
        map.put("euclideanDistance", "euclidean_distance");
        map.put("brayCurtis", "bray_curtis");
        map.put("pearsonCorr", "pearson_corr");
        map.put("spearmanCorr", "spearman_corr");
        map.put("dotProduct", "dot_product");
        map.put("unweightedSpectralEntropy", "unweighted_spectral_entropy");
        map.put("weightedSpectralEntropy", "weighted_spectral_entropy");
        map.put("heuristicSpectralEntropy", "heuristic_spectral_entropy");
        map.put("numMatchedFragments", "num_matched_fragments");
        map.put("deltaRTLOESS", "delta_RT_loess");
        map.put("deltaRTLOESSreal", "delta_RT_loess_real");
        map.put("deltaRTLOESSnormalized", "delta_RT_loess_normalized");
        map.put("RTprobabilityUnifPrior", "RT_probability_unif_prior");
        map.put("calibratedRT", "calibrated_RT");
        map.put("predRTrealUnits", "pred_RT_real_units");
        map.put("predictedRT", "predicted_RT");
        map.put("deltaIMLOESS", "delta_IM_loess");
        map.put("deltaIMLOESSnormalized", "delta_IM_loess_normalized");
        map.put("ionmobility", "ion_mobility");
        map.put("IMprobabilityUnifPrior", "IM_probability_unif_prior");
        map.put("predictedIM", "predicted_IM");
        map.put("detectProtSpearmanDiff", "detect_prot_spearman_diff");
        map.put("detectSubtractMissing", "detect_subtract_missing");
        map.put("hypergeometricProbability", "hypergeometric_probability");
        map.put("intersection", "intersection");
        map.put("adjacentSimilarity", "adjacent_similarity");
        map.put("bestScan", "best_scan");
        map.put("bootstrapSimilarity", "bootstrap_similarity");
        map.put("peptideCounts", "peptide_counts");
        map.put("top6matchedIntensity", "top6_matched_intensity");
        return map;
    }
    //////////////////////////////////////////////////////////////////////////////////////////////////////
    //plotting
    public static String plotExtension = "png";
    public static Float loessScatterOpacity = 0.35f;
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    //methods
    public static Boolean requirePinMzml = true;
    public static String peptideListDirectory = "";
    public void updateOutputDirectory() {
        if (requirePinMzml) {
            if (outputDirectory == null) {
                //the output goes beside the pin files when no outputDirectory is given
                if (pinPepXMLDirectory == null) {
                    throw new FatalException("pinPepXMLDirectory must be provided");
                }
                String[] pinFiles = pinPepXMLDirectory.split(" ");
                String output;
                if (pinFiles.length == 1) {
                    output = pinFiles[0];
                } else {
                    output = MyFileUtils.findDeepestCommonDirectory(pinFiles);
                }

                File newFile = new File(output);
                if (newFile.isDirectory()) {
                    outputDirectory = output + File.separator + "MSBooster";
                } else { //file
                    outputDirectory = newFile.getAbsoluteFile().getParent() + File.separator + "MSBooster";
                }
                MyFileUtils.createWholeDirectory(outputDirectory);
            }
            figureDirectory = outputDirectory + File.separator + "MSBooster_plots";
        } else {
            outputDirectory = peptideListDirectory;
        }
    }
    public void updateInputPaths() {
        if (spectraRTPrefix == null) {
            spectraRTPrefix = outputDirectory + File.separator + "spectraRT";
        }
        if (detectPredInput == null) {
            detectPredInput = outputDirectory + File.separator + "detect.tsv";
        }
    }

    //////////////////deprecated/////////////////////////
    public static Boolean useMultipleCorrelatedFeatures = false;
}
