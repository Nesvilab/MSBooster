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

import allconstants.*;

import koinaclasses.KoinaMethods;
import koinaclasses.KoinaModelRegistry;
import koinaclasses.KoinaModelSpec;
import koinaclasses.KoinaPreCheck;

import transferlearn.fragcast.FragCastModelBundle;

import utils.FatalException;
import utils.Model;
import utils.MyFileUtils;

import java.io.*;

import java.util.*;

import java.util.concurrent.ScheduledThreadPoolExecutor;

import static allconstants.Constants.versionNumber;
import static mainsteps.MainUtils.*;
import static mainsteps.ParameterUtils.*;
import static utils.Print.*;

//this is what I use in the java jar file
public class MainClass {
    public static ScheduledThreadPoolExecutor executorService;

    public static void main(String[] args) throws Exception {
        //before the first line: Print's date format takes the default locale when it is first used
        Locale.setDefault(Locale.US);
        printInfo(versionNumber);
        run(args);
    }

    /**
     * Everything {@link #main} does but print the version line, for a caller that has printed its own:
     * FragCastPredictor runs this with createPredFileOnly to collect the peptides of its pin files.
     */
    public static void run(String[] args) throws Exception {
        long runStart = System.nanoTime();
        Locale.setDefault(Locale.US);
        Thread.setDefaultUncaughtExceptionHandler((t, e) -> {
			printFatal(e);
			System.exit(1);
		});

        try {
            HashMap<String, String> params = new HashMap<>();

            //accept command line inputs
            if (args.length == 0) {
                throw new FatalException("No parameters given. Run java -jar " + ParameterUtils.jarName()
                        + " --paramsList <file>, or give each parameter as --<name> <value>; --help writes an "
                        + "example parameter file");
            }
            processCommandLineInputs(args, params);

            //read in MSFragger parameters
            if (params.containsKey("fragger")) { //Will override paramsList
                if (!params.get("fragger").equals("null")) {
                    boolean readParams = true;
                    //check for dda or dia params
                    String originalFragger = params.get("fragger");
                    File f = new File(originalFragger);
                    if (!f.exists()) {
                        String ddaPath = originalFragger.replace(".params", "_dda.params");
                        f = new File(ddaPath);

                        if (f.exists()) {
                            params.put("fragger", ddaPath);
                        } else {
                            String diaPath = originalFragger.replace(".params", "_dia.params");
                            f = new File(diaPath);

                            if (f.exists()) {
                                params.put("fragger", diaPath);
                            } else {
                                printWarn("MSFragger parameter file " + originalFragger +
                                        " not found, so its search settings are not read");
                                readParams = false;
                            }
                        }
                    }

                    if (readParams) {
                        readFraggerParams(params);
                    }
                }
            }

            //adding to different constants classes, and setting input/output paths
            updateConstants(params);

            //A model bundle names the weights every later prediction loads, so it is opened here,
            //before any model is selected: setMS2model and its siblings below read the per-property
            //parameters it fills in. Naming an unreadable one is an error rather than something to
            //carry on past - the run would otherwise silently rescore with the pretrained models the
            //user was replacing.
            try {
                FragCastModelBundle.applyToConstants();
            } catch (IOException e) {
                printError(e.getMessage());
                System.exit(1);
            }

            //defining num threads
            if (Constants.numThreads <= 0) {
                Runtime run = Runtime.getRuntime();
                Constants.numThreads = run.availableProcessors() - 1;
            } //otherwise use user-defined
            executorService = new ScheduledThreadPoolExecutor(Constants.numThreads);

            //check that at least pinPepXMLDirectory and mzmlDirectory are provided
            if (Constants.pinPepXMLDirectory == null) {
                throw new FatalException("pinPepXMLDirectory must be provided");
            }
            if (Constants.mzmlDirectory == null) {
                throw new FatalException("mzmlDirectory must be provided");
            }
            //get matched pin files for mzML files
            PinMzmlMatcher pmMatcher = new PinMzmlMatcher(Constants.mzmlDirectory, Constants.pinPepXMLDirectory);

            //checking plot output is fine extension
            HashSet<String> extensions = new HashSet<>(Arrays.asList("png", "pdf"));
            if (!extensions.contains(Constants.plotExtension.toLowerCase())) {
                printError("plotExtension must be one of png or pdf, not " + Constants.plotExtension);
                System.exit(1);
            }

            //calculate actual parts per million
            if (Constants.ppmTolerance <= 0f) { //not manually set
                Constants.ppmTolerance = Constants.highResppmTolerance;
            }
            Constants.lowResppmTolerance = Constants.lowResppmTolerance / 1000000f;
            Constants.highResppmTolerance = Constants.highResppmTolerance / 1000000f;
            Constants.ppmTolerance = Constants.ppmTolerance / 1000000f;

            //checking constants are appropriate
            //robust to if url has / or not
            if (!Constants.KoinaURL.isEmpty() &&
                    Constants.KoinaURL.charAt(Constants.KoinaURL.length() - 1) != '/') {
                Constants.KoinaURL += "/";
            }

            //collecting mass offsets
            if (!Objects.equals(Constants.massDiffToVariableMod, "0")) {
                if (!Constants.massesForLoessCalibration.isEmpty()) {
                    Constants.massesForLoessCalibration += ",";
                }
                if (!Constants.massOffsetsDetailed.isEmpty()) {
                    Constants.massesForLoessCalibration += Constants.massOffsetsDetailed;
                } else if (!Constants.massOffsets.isEmpty()) {
                    Constants.massesForLoessCalibration += Constants.massOffsets;
                }
            }

            //update fragment ion types based on fragmentation type
            FragmentIonConstants.makeFragmentIonHierarchy();
            Constants.matchedIntensitiesFeatures = Constants.makeMatchedIntensitiesFeatures();
            Constants.peakCountsFeatures = Constants.makePeakCountsFeatures();
            Constants.predIntensitiesFeatures = Constants.makePredIntensitiesFeatures();
            Constants.individualSpectralSimilaritiesFeatures = Constants.makeIndividualSpectralSimilarities();
            Constants.intensitiesDifferenceFeatures = Constants.makeintensitiesDifference();

            //exit if no models used
            if (!Constants.useSpectra && !Constants.useRT && !Constants.useIM) {
                printInfo("useSpectra, useRT, and useIM are all false. Exiting.");
                System.exit(0);
            }

            //if best model search, initially set models to nothing
            if (Constants.findBestSpectraModel) {
                Constants.spectraModel = "";
            }
            if (Constants.findBestRtModel) {
                Constants.rtModel = "";
            }
            if (Constants.findBestImModel) {
                Constants.imModel = "";
            }

            //make models properly uppercased, or throw error if not right
            //a name MSBooster does not know, such as the PredFull of former versions, ends the run with status 1
            LowercaseModelMapper lmm = new LowercaseModelMapper();
            HashMap<String, String> modelMapper = lmm.getLowercaseToModel();
            Constants.spectraModel = modelName("spectra", "spectraModel", Constants.spectraModel, modelMapper,
                    KoinaModelSpec.Kind.MS2);
            Constants.rtModel = modelName("RT", "rtModel", Constants.rtModel, modelMapper, KoinaModelSpec.Kind.RT);
            Constants.imModel = modelName("IM", "imModel", Constants.imModel, modelMapper, KoinaModelSpec.Kind.IM);
            Constants.auxSpectraModel = modelName("auxiliary spectra", "auxSpectraModel", Constants.auxSpectraModel,
                    modelMapper, KoinaModelSpec.Kind.MS2);
            //a model chosen for a property the run predicts that cannot encode the search's isobaric label ends the
            //run now, before any model is called. A model chosen by the best-model search is checked when the input
            //files are made, and the search leaves such models out
            if (Constants.useSpectra) {
                KoinaPreCheck.checkIsobaricLabel(Constants.spectraModel);
                KoinaPreCheck.checkIsobaricLabel(Constants.auxSpectraModel);
                //so does a model whose NCE range to calibrate over is empty (minNCE, maxNCE); the best-model
                //search checks its candidates before it tries any
                NceConstants.requireCalibrationRange(Constants.spectraModel);
                NceConstants.requireCalibrationRange(Constants.auxSpectraModel);
            }
            if (Constants.useRT) {
                KoinaPreCheck.checkIsobaricLabel(Constants.rtModel);
            }
            if (Constants.useIM) {
                KoinaPreCheck.checkIsobaricLabel(Constants.imModel);
            }

            //set models
            KoinaMethods km = new KoinaMethods(pmMatcher);
            if (Constants.findBestRtModel || Constants.findBestSpectraModel || Constants.findBestImModel ||
                    ModelCollections.KoinaMS2models.contains(Constants.spectraModel) ||
                    ModelCollections.KoinaRTmodels.contains(Constants.rtModel) ||
                    ModelCollections.KoinaIMmodels.contains(Constants.imModel) ||
                    ! Constants.auxSpectraModel.isEmpty()
            ) {
                km.getTopPeptides();
            }
            //Custom FragCast weights are named per property, and FragCast rejects naming its MS2
            //weights alongside the flag that selects its built-in fast ones. The same check runs
            //inside buildCommand, which a best-model search reaches before this block finishes, so
            //both are caught here and reported as the parameter conflict they are rather than as a
            //stack trace out of a candidate evaluation.
            ArrayList<Model> models = new ArrayList<>();
            try {
                Model spectraModel = setMS2model(km);
                if (!spectraModel.name.isEmpty()) {
                    models.add(spectraModel);
                }
                Model rtModel = setRTmodel(km, pmMatcher);
                if (!rtModel.name.isEmpty()) {
                    models.add(rtModel);
                }
                Model imModel = setIMmodel(km, pmMatcher);
                if (!imModel.name.isEmpty()) {
                    models.add(imModel);
                }
                Model auxSpectraModel = setAuxMS2model();
                if (!auxSpectraModel.name.isEmpty()) {
                    models.add(auxSpectraModel);
                }
                Constants.foundBest = true;
                if (FragCastWeights.fromConstants().supersedesFastFlag(
                        FragCastModels.jobUsesFastSpecModel(models))) {
                    //not an error: the ONNX declares its own architecture, so a fine-tuned fast
                    //model runs fast. Said out loud because a Conformer file put here would quietly
                    //run the Conformer for a job that asked for the fast model.
                    printWarn("FragCastSpecOnnx names the MS2 weights, so " + FragCastModels.FAST +
                            " selects nothing further; the weights file decides which model runs.");
                }
            } catch (IllegalArgumentException e) {
                printError(e.getMessage());
                System.exit(1);
            }
            if (ModelCollections.KoinaRTmodels.contains(Constants.rtModel) ||
                    ModelCollections.KoinaMS2models.contains(Constants.spectraModel) ||
                    ModelCollections.KoinaIMmodels.contains(Constants.imModel)) {
                Constants.useKoina = true;
            }

            //update features
            String[] featuresArray = updateFeatures();

            //create file for spectral and RT prediction
            //ignore if files already created
            boolean createSpectraRTPredFile = false;
            if (featuresArray.length > 0) {
                createSpectraRTPredFile = true;
            }
            //if pred file ready, skip pred file creation. Assumes that either all or none of pred files are ready
            if (Constants.spectraPredFile != null || Constants.RTPredFile != null || Constants.IMPredFile != null) {
                createSpectraRTPredFile = false;
            }

            //generate input files for prediction models
            if (createSpectraRTPredFile || Constants.createPredFileOnly) {
                makeInputFiles(pmMatcher, models, km);
                if (Constants.createPredFileOnly) {
                    return;
                }
            }
            km = null;

            //generate predictions
            if (createSpectraRTPredFile) {
                getPredictionFiles(models, executorService);
            }

            //create new pin file with features
            PercolatorFormatter.editPin(pmMatcher, featuresArray, Constants.editedPinSuffix, executorService);
            executorService.shutdown();

            //delete pred files
            if (Constants.deletePreds) {
                deletePredFiles();
            }

            //clean directories
            MyFileUtils.deleteWholeDirectory(Constants.outputDirectory + File.separator + "best_model");
            MyFileUtils.deleteWholeDirectory(Constants.outputDirectory + File.separator + "NCE_calibration");
            MyFileUtils.deleteWholeDirectory(Constants.JsonDirectory);

            //finalize parameter file with final selected models, citations, and spectral file for PDV
            finalizeParameterFile(models);

            int pins = pmMatcher.pinFiles.length;
            printInfo("Rescored " + pins + (pins == 1 ? " pin file" : " pin files") + " in " +
                    String.format("%.1f", (System.nanoTime() - runStart) / 1e9) + "s");
            System.exit(0);
        } catch (Exception e) {
            printFatal(e);
            if (executorService != null) {
                executorService.shutdown();
            }
            System.exit(1);
        }
    }

    /**
     * Says why the run stops. A FatalException, such as a KoinaException, also one a task threw on another thread
     * (wrapped in an ExecutionException), carries a message for the user, which is printed as an error; anything
     * else is printed with its stack trace. The uncaught-exception handlers call it too: this class's own, and those
     * of FragCastLocalWorkflow and FragCastPredictor, which read the parameters through the same code.
     */
    public static void printFatal(Throwable e) {
        FatalException fatal = FatalException.in(e);
        if (fatal != null) {
            printError(fatal.getMessage());
        } else {
            e.printStackTrace();
        }
    }

    /**
     * The name of a model as MSBooster spells it, from the name a parameter gives in any case. An empty name is no
     * model, and stays empty.
     *
     * @param what             the property the model predicts, as the message names it: "spectra", "RT", "IM" or
     *                         "auxiliary spectra"
     * @param parameter        the parameter that names the model, such as spectraModel
     * @param model            the name it gives
     * @param lowercaseToModel every model name in lower case, to the name (LowercaseModelMapper)
     * @param kind             the kind of Koina model the parameter takes, for the names the message lists
     * @throws FatalException if MSBooster has no model of that name
     */
    static String modelName(String what, String parameter, String model, Map<String, String> lowercaseToModel,
                            KoinaModelSpec.Kind kind) {
        String name = lowercaseToModel.get(model.toLowerCase());
        if (name != null) {
            return name;
        }
        List<String> koinaModels = new ArrayList<>();
        for (KoinaModelSpec spec : KoinaModelRegistry.all()) {
            if (spec.kind() == kind) {
                koinaModels.add(spec.name());
            }
        }
        throw new FatalException("No " + what + " model called " + model + " (" + parameter + "). The Koina "
                + what + " models MSBooster can call are " + String.join(", ", koinaModels));
    }
}
