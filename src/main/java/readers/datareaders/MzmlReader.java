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

package readers.datareaders;

import allconstants.Constants;
import allconstants.FragmentIonConstants;
import allconstants.NceConstants;
import features.rtandim.IMFunctions;
import features.rtandim.LinearEquation;
import features.rtandim.LoessUtilities;
import features.rtandim.MassOffsetGroup;
import features.rtandim.RTFunctions;
import features.rtandim.fragalign.FragAlignRegression;
import features.rtandim.fragalign.HermiteSpline;
import java.util.function.DoubleUnaryOperator;
import mainsteps.IsfRtOverride;
import mainsteps.MzmlScanNumber;
import mainsteps.PeptideObj;
import peptideptmformatting.PeptideFormatter;
import predictions.PredictionEntryHashMap;
import readers.MgfFileReader;
import umich.ms.datatypes.LCMSDataSubset;
import umich.ms.datatypes.scan.IScan;
import umich.ms.datatypes.scan.StorageStrategy;
import umich.ms.datatypes.scancollection.impl.ScanCollectionDefault;
import umich.ms.fileio.exceptions.FileParsingException;
import umich.ms.fileio.filetypes.mzml.MZMLFile;
import umontreal.ssj.probdist.EmpiricalDist;
import utils.FatalException;
import utils.Multithreader;
import utils.StatMethods;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.*;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

import static allconstants.Constants.minLinearRegressionSize;
import static allconstants.Constants.minLoessRegressionSize;
import static allconstants.FragmentIonConstants.allowedFragmentationTypes;
import static utils.Print.printInfo;
import static utils.Print.printWarn;
import static utils.StatMethods.*;

public class MzmlReader {
    public final String pathStr;
    public ScanCollectionDefault scans; //need to implement serializable
    //double[] mzFreqs; //this can never be changed once set. It would be difficult if mzFreqs could change, as weighted
                      //similarity measures might be calculated using different weights. If you want to use different
                      //weights, just make new mzmlReader object

    private ConcurrentSkipListMap<Integer, MzmlScanNumber> scanNumberObjects = new ConcurrentSkipListMap<>();
    private float[] betas;
    public ArrayList<Float>[] RTbins = null;
    public float[][] RTbinStats;
    public HashMap<String, DoubleUnaryOperator> RTLOESS = new HashMap<>();
    public HashMap<String, ConcurrentSkipListMap<Double, Double>> irtToMinutes = new HashMap<>();
    public int unifPriorSize;
    public float unifProb;
    public int[] unifPriorSizeIM;
    public float[] unifProbIM;
    public ArrayList<Float>[][] IMbins = null;
    public float[][][] IMbinStats = new float[IMFunctions.numCharges][2 * Constants.IMbinMultiplier + 1][3];
    public ArrayList<HashMap<String, DoubleUnaryOperator>> IMLOESS = new ArrayList<>();
    public HashMap<String, double[][]> expAndPredRTs;
    public HashMap<String, double[][]> expAndPredRTsMinutes = new HashMap<>();
    public HashMap<Integer, HashMap<String, double[][]>> expAndPredIMsHashMap = new HashMap<>();
    public HashMap<String, ArrayList<String>> RTpeptides;
    public HashMap<String, ArrayList<String>> IMpeptides = new HashMap<>();
    public List<Future> futureList = new ArrayList<>(Constants.numThreads);
    //parsed calibration groups, cached so each key is parsed once instead of once per PSM.
    //read from the worker threads of the predict/calculate methods below, hence concurrent
    private final ConcurrentHashMap<String, MassOffsetGroup> massOffsetGroups = new ConcurrentHashMap<>();

    private MassOffsetGroup massOffsetGroup(String mass) {
        return massOffsetGroups.computeIfAbsent(mass, MassOffsetGroup::of);
    }

    //an MGF file not read yet: MgfFileReader reads it whole when its spectra are first needed (loadMgf)
    private boolean mgfPending = false;
    //why reading the MGF file failed, thrown again to later callers rather than reading the file once more
    private FatalException mgfFailure;

    /** Reads an mzML file, or an MGF file, whose scans stay null. */
    public MzmlReader(String filename) throws FileParsingException, ExecutionException, InterruptedException {
        Path path = Paths.get(filename);
        pathStr = path.toString();
        if (pathStr.toLowerCase(Locale.ROOT).endsWith(".mgf")) {
            mgfPending = true;
            return;
        }
        MZMLFile source = new MZMLFile(pathStr);
        source.setExcludeEmptyScans(true);

        scans = new ScanCollectionDefault(true);
        scans.setDefaultStorageStrategy(StorageStrategy.SOFT);
        scans.setDataSource(source);
        source.setNumThreadsForParsing(Constants.numThreads);

        //this.getMzFreq(); only if we end up using weights
    }

    public MzmlReader(MgfFileReader mgf) throws FileParsingException, ExecutionException, InterruptedException { //uncalibrated mgf from MSFragger .d search
        pathStr = mgf.filenames.get(0);

        scanNumberObjects.putAll(mgf.scanNumberObjects);
        mgf.clear();
        //this.getMzFreq(); only if we end up using weights
    }

    //get experimental spectra

    //getting fragment frequency distribution
    //final output might be edited to optionally add something to multiply at the end
    //this might be useful since the mz intensities are on a different scale
//    public double[] getMzFreq() {
//        if (mzFreqs != null) {
//            return this.mzFreqs;
//        } else {
//            int scanLimit = scans.getScanCount();
//            int scanNum = 0;
//            HashMap<Integer, int[]> mzCounts = new HashMap<>();
//
//            while (scanNum < scanLimit) {
//                try {
//                    IScan ms2Scan = scans.getNextScanAtMsLevel(scanNum, 2);
//
//                    //increase count by 1
//                    double[] mzs = ms2Scan.fetchSpectrum().getMZs();
//                    for (double mz : mzs) {
//                        int binIndex = (int) Math.floor(mz / Constants.binwidth);
//
//                        int[] value = mzCounts.get(binIndex);
//                        if (value == null) {
//                            mzCounts.put(binIndex, new int[]{1});
//                        } else {
//                            value[0]++;
//                        }
//                    }
//
//                    //increase scan number
//                    scanNum = ms2Scan.getNum();
//                } catch (Exception e) {
//                    break;
//                }
//            }
//
//            //find max binIndex
//            int maxKey = Collections.max(mzCounts.keySet());
//
//            //create list
//            int[] countsList = new int[maxKey];
//            for (Map.Entry<Integer, int[]> entry : mzCounts.entrySet()) {
//                int binIndex = entry.getKey();
//                int counts = entry.getValue()[0];
//
//                countsList[binIndex - 1] = counts;
//            }
//
//            //sliding window average
//            double[] averagedCountsList = new double[maxKey];
//            for (int i = 0; i < maxKey; i++) {
//                double newLeft = Math.max(0, i - Constants.mzFreqWindow);
//                double newRight = Math.min(maxKey, i + Constants.mzFreqWindow + 1);
//                double sum = 0;
//
//                for (int j = (int) newLeft; j < newRight; j++) {
//                    sum += countsList[j];
//                }
//                double avg = sum / (newRight - newLeft);
//                if (avg > 0) {
//                    averagedCountsList[i] = 1 / avg;
//                } else {
//                    averagedCountsList[i] = 0; //fragment never detected, just ignore
//                }
//            }
//            this.mzFreqs = averagedCountsList;
//            return averagedCountsList;
//        }
//    }

    /**
     * Reads a pending MGF file into scanNumberObjects, on a pool of its own, since the caller may be a task on the
     * run's pool.
     */
    private synchronized void loadMgf() {
        if (mgfFailure != null) {
            throw mgfFailure;
        }
        if (!mgfPending) {
            return;
        }
        ExecutorService pool = Executors.newFixedThreadPool(Math.max(1, Constants.numThreads));
        try {
            MgfFileReader mgf = new MgfFileReader(pathStr, true, pool, "");
            scanNumberObjects.putAll(mgf.scanNumberObjects);
            mgf.clear();
        } catch (FatalException e) {
            mgfFailure = e;
            throw e;
        } finally {
            pool.shutdown();
        }
        mgfPending = false;
    }

    public void createScanNumObjects(ExecutorService executorService)
            throws FileParsingException, ExecutionException, InterruptedException {
        if (scans == null) { //an MGF file, which MgfFileReader reads whole
            loadMgf();
            return;
        }
        scans.loadData(LCMSDataSubset.MS2_WITH_SPECTRA);
        Multithreader mt = new Multithreader(scans.getMapNum2scan().size(), Constants.numThreads);
        futureList.clear();

        IScan[] scanList = scans.getMapNum2scan().values().toArray(new IScan[0]);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    IScan scan = scanList[j];
                    if (scan.getMsLevel() != 1) {
                        try {
                            scanNumberObjects.put(scan.getNum(), new MzmlScanNumber(scan));
                        } catch (FileParsingException e) {
                            throw new RuntimeException(e);
                        }
                    }
                }
            }));
        }

        for (Future future : futureList) {
            future.get();
        }
        scans.reset();
    }

    public MzmlScanNumber getScanNumObject(int scanNum) throws FileParsingException {
        MzmlScanNumber msn = scanNumberObjects.get(scanNum);
        if (msn == null && scans == null) { //an MGF file, which MgfFileReader reads whole
            loadMgf();
            msn = scanNumberObjects.get(scanNum);
            if (msn == null) {
                throw new FatalException(new File(pathStr).getName() + " has no spectrum numbered " + scanNum
                        + ", which the pin names as a ScanNr");
            }
        }
        if (msn == null) {
            //load scan if not there
            LCMSDataSubset subset = new LCMSDataSubset(scanNum, scanNum + 1,
                    Collections.singleton(2), null);
            scans.loadData(subset);
            IScan scan = scans.getScanByNum(scanNum);
            msn = new MzmlScanNumber(scan);
            scanNumberObjects.put(scanNum, msn);
        }
        return msn;
    }

    public NavigableSet<Integer> getScanNums() {
        loadMgf();
        return scanNumberObjects.keySet();
    }

    public void detectMassSpecType() {
        if (scans == null) { //an MGF file, which has no filter string
            return;
        }
        IScan scan = scans.getScanByNum(getScanNums().first());
        if ((!Constants.hasITMS) && (scan.getFilterString() != null)) {
            if (scan.getFilterString().contains("ITMS")) {
                Constants.hasITMS = true;
                Constants.ppmTolerance = Constants.lowResppmTolerance;
                printInfo("Switching to low res MS2 peak matching");
            }
        }
    }

    //TODO: for now, assume 1 fragmentation type only
    public void setFragmentationTypeAndNCE() {
        //set auto to empty
        if (Constants.FragmentationType.equalsIgnoreCase("auto")) {
            try {
                IScan scan = scans.getScanByNum(getScanNums().first());
                String[] nceInfo = scan.getFilterString().split("@");
                if (nceInfo.length > 1) {
                    for (String s : Arrays.copyOfRange(nceInfo, 1, nceInfo.length)) {
                        String fragmentationInfo = s.split(" ")[0];
                        StringBuilder fragmentationType = new StringBuilder();
                        for (int i = 0; i < fragmentationInfo.length(); i++) {
                            char myChar = fragmentationInfo.charAt(i);
                            if (Character.isDigit(myChar)) {
                                if (allowedFragmentationTypes.contains(fragmentationType.toString().toUpperCase())) {
                                    NceConstants.mzmlNCEs.put(
                                            fragmentationType.toString().toUpperCase(), fragmentationInfo.substring(i));
                                } else {
                                    printInfo(fragmentationType.toString().toUpperCase() + " is not an allowed fragmentation type "
                                            + "(allowed: " + allowedFragmentationTypes + "). Using HCD at NCE " + NceConstants.NCE);
                                    NceConstants.mzmlNCEs.put("HCD", String.valueOf(NceConstants.NCE));
                                }
                                break;
                            } else {
                                fragmentationType.append(myChar);
                            }
                        }
                    }
                } else {
                    printInfo("No fragmentation type in the filter string of " + new File(pathStr).getName()
                            + ". Using HCD at NCE " + NceConstants.NCE);
                    NceConstants.mzmlNCEs.put("HCD", String.valueOf(NceConstants.NCE));
                }
            } catch (NullPointerException e) { //like in DIA-Umpire, there is no filter string
                printInfo("No filter string in " + new File(pathStr).getName() + ". Using HCD at NCE "
                        + NceConstants.NCE);
                NceConstants.mzmlNCEs.put("HCD", String.valueOf(NceConstants.NCE));
            }
        } else {
            if (allowedFragmentationTypes.contains(Constants.FragmentationType.toUpperCase())) {
                NceConstants.mzmlNCEs.put(Constants.FragmentationType.toUpperCase(), String.valueOf(NceConstants.NCE));
            } else {
                printInfo(Constants.FragmentationType.toUpperCase() + " is not an allowed fragmentation type "
                        + "(allowed: " + allowedFragmentationTypes + "). Using HCD at NCE " + NceConstants.NCE);
                NceConstants.mzmlNCEs.put("HCD", String.valueOf(NceConstants.NCE));
            }
        }
        Constants.FragmentationType = NceConstants.mzmlNCEs.keySet().iterator().next();

        if (!Constants.FragmentationType.equals("HCD") && !Constants.FragmentationType.equals("CID")) {
            FragmentIonConstants.annotatePredfullLikeUnispec = false;
        }
    }

    //can consider method for setting single pepxml entry
//    public void setPepxmlEntries(pepXMLReader xmlReader, int rank, SpectralPredictionMapper spm) throws AssertionError, Exception {
//        String[] peptides = xmlReader.getXMLpeptides();
//        int[] tdArray = xmlReader.getTargetOrDecoy();
//        int[] scanNums = xmlReader.getScanNumbers();
//        String[] escore = xmlReader.getEScore();
//
//        int iterations = scanNums.length;
//
//        for (int i = 0; i < iterations; i++) {
//            String pep = peptides[i];
//            scanNumberObjects.get(scanNums[i]).setPeptideObject(pep, rank, tdArray[i], escore[i],
//                    spm.getPreds());
//        }
//    }

    class setScanNumPepObj implements Runnable {
        private final ArrayList<String> lines = new ArrayList<>();
        private final int scanNum;
        private final PredictionEntryHashMap allPreds;
        private final int specIdx;
        private final int pepIdx;
        private final int rankIdx;
        private final int labelIdx;
        private final int eScoreIdx;
        private final boolean calcEvalue;
        private final Map<String, IsfAnnotation> isfAnnotations;
        private final IsfRtOverride isfOverride;
        public setScanNumPepObj(String scanNum, PredictionEntryHashMap allPreds,
                                int specIdx, int pepIdx, int rankIdx, int labelIdx, int eScoreIdx, boolean calcEvalue,
                                Map<String, IsfAnnotation> isfAnnotations, IsfRtOverride isfOverride) {
            this.scanNum = Integer.parseInt(scanNum);
            this.allPreds = allPreds;
            this.specIdx = specIdx;
            this.pepIdx = pepIdx;
            this.rankIdx = rankIdx;
            this.labelIdx = labelIdx;
            this.eScoreIdx = eScoreIdx;
            this.calcEvalue = calcEvalue;
            this.isfAnnotations = isfAnnotations;
            this.isfOverride = isfOverride;
        }

        //TODO move this to parallel part
        public void add(String line) {
            lines.add(line);
        }

        @Override
        public void run() {
            for (String line : lines) {
                String[] row = line.split("\t");
                String[] periodSplit = row[specIdx].split("\\.");
                PeptideFormatter pep = new PeptideFormatter(row[pepIdx],
                        periodSplit[periodSplit.length - 1].split("_")[0], "pin");
                int rank = PinReader.rankOf(row, rankIdx, specIdx);
                int td = Math.max(0, Integer.parseInt(row[labelIdx]));
                String escore;
                if (calcEvalue) {
                    escore = String.valueOf(Math.exp(15.0 - Double.parseDouble(row[eScoreIdx])));
                } else {
                    escore = String.valueOf(Math.pow(10, Double.parseDouble(row[eScoreIdx])));
                }

                try {
                    getScanNumObject(scanNum).setPeptideObject(pep, rank, td, escore, allPreds, true,
                            isfAnnotations.get(IsfAnnotation.key(scanNum, rank)), isfOverride);
                } catch (Exception e) {
                    throw new RuntimeException(e);
                }
            }
        }
    }
    /**
     * @param isfAnnotations MSFragger's in-source fragment annotations of this pin's PSMs, keyed by
     *                       {@link IsfAnnotation#key}; an annotated PSM is scored against its parent's
     *                       predicted RT
     */
    public void setPinEntries(PinReader pin, PredictionEntryHashMap allPreds, ExecutorService executorService,
                              Map<String, IsfAnnotation> isfAnnotations) throws AssertionError, Exception {
        IsfRtOverride isfOverride = new IsfRtOverride();
        allPreds.preprocessPredictedSpectra(executorService,
                FragmentIonConstants.primaryFragmentIonTypes, FragmentIonConstants.auxFragmentIonTypes);
        futureList.clear();
        createScanNumObjects(executorService);

        String currentScanNum = "-1";
        setScanNumPepObj task = null;
        int limit = pin.scanNumIdx + 2;
        while (pin.next(false)) {
            try {
                //get scanNum as string
                String scanNum = pin.line.split("\t", limit)[pin.scanNumIdx];
                if (!Objects.equals(scanNum, currentScanNum)) {
                    //send previous setScanNumPepObj
                    if (task != null) {
                        futureList.add(executorService.submit(task));
                    }

                    //make new setScanNumPepObj
                    currentScanNum = scanNum;
                    task = new setScanNumPepObj(currentScanNum, allPreds,
                            pin.specIdx, pin.pepIdx, pin.rankIdx, pin.labelIdx, pin.eScoreIdx, pin.calcEvalue,
                            isfAnnotations, isfOverride);
                }
                //add to it
                task.add(pin.line);
            } catch (Exception e) {
                e.printStackTrace();
                System.exit(1);
            }
        }
        try {
            futureList.add(executorService.submit(task));
        } catch (Exception e) {
            e.printStackTrace();
            System.exit(1);
        }
        for (Future future : futureList) {
            future.get();
        }

        //check how many skipped entries
        int skipped = 0;
        for (MzmlScanNumber msn : scanNumberObjects.values()) {
            skipped += msn.skippedPSMs.get();
        }
        if (skipped != 0) {
            printWarn(new File(pin.name).getName() + ": " + skipped
                    + (skipped == 1 ? " PSM has no prediction" : " PSMs have no prediction"));
        }

        //set RT filter
        float maxRT = pin.getRT();
        pin.close();
        pin.reset();

        if (Constants.realMinuteFilter == 10000f) {
            if (Constants.percentRTgradientFilter != 100f) {
                Constants.realMinuteFilter = Constants.percentRTgradientFilter / 100 *
                        maxRT;
                printInfo("Setting minute filter to " + Constants.realMinuteFilter);
            }
        }
    }

    public void setBetas(int RTregressionSize) throws FileParsingException {
        betas = RTFunctions.getBetas(this, RTregressionSize);
    }
    public void setBetas() {
        betas = RTFunctions.getBetas(expAndPredRTs.get(""));
    }

    public float[] getBetas() {
        return betas;
    }

    //get normalized RTs for regression
    public void normalizeRTs(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }
                    msn.normalizedRT = RTFunctions.normalizeRT(betas, msn.RT);

                    //now calculate deltaRTs
                    for (PeptideObj pep : msn.peptideObjects) {
                        if (pep == null) {
                            break;
                        }
                        pep.deltaRT = Math.abs(msn.normalizedRT - pep.RT);
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void setRTbins() throws IOException, FileParsingException {
        RTbins = RTFunctions.RTbins(this);
    }

    public void setIMbins() throws IOException, FileParsingException {
        IMbins = IMFunctions.IMbins(this);
    }

    public ArrayList<Float>[] getRTbins() {
        return RTbins;
    }

    public void calculateBinStats(String mode) {
        if (mode.equals("RT")) {
            RTbinStats = characterizebins(RTbins, Constants.RTIQR);

            //smoothing with window of 1
            //could make it at statmethods method
            for (int window = 0; window < RTbinStats.length; window++) {
                float[] b = RTbinStats[window];
                if (b.length < 2) {
                    continue;
                }

                RTbinStats[window] = movingAverage(b, 1);
            }
        } else if (mode.equals("IM")) {
            for (int charge = 0; charge < IMbins.length; charge ++) {
                IMbinStats[charge] = characterizebins(IMbins[charge], Constants.IMIQR);

                //smoothing with window of 1
                //could make it at statmethods method
                for (int window = 0; window < IMbinStats[charge].length; window++) {
                    float[] b = IMbinStats[charge][window];
                    if (b.length < 2) {
                        continue;
                    }

                    IMbinStats[charge][window] = movingAverage(b, 1);
                }
            }
        }
    }

    public void setRTBinSizes(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }

                    //also set bin size, for use with uniform prior prob
                    int idx = (int) (msn.RT * Constants.RTbinMultiplier);
                    msn.RTbinSize = RTbins[idx].size();
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    //apply stats to every scan number baseed on RT bin
    public void calculateDeltaRTbinAndRTzscore(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }

                    //get stats based on experimental RT bin
                    int idx = (int) (msn.RT * Constants.RTbinMultiplier);
                    float binMean = RTbinStats[idx][0];
                    float binStd = RTbinStats[idx][1];

                    //also set bin size, for use with uniform prior prob
                    //msn.RTbinSize = RTbins[idx].size();

                    //now calculate deltaRTs
                    for (PeptideObj pep : msn.peptideObjects) {
                        if (pep == null) {
                            break;
                        }
                        pep.deltaRTbin = Math.abs(binMean - pep.RT);
                        pep.RTzscore = Math.abs(zscore(pep.RT, binMean, binStd));
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void calculateDeltaRTLOESSnormalized(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                HashMap<String, Double> LOESSRT = new HashMap<>();
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }

                    //get stats based on experimental RT bin
                    int idx = (int) (msn.RT * Constants.RTbinMultiplier);
//                    float binStd = RTbinStats[idx][1];
                    float binIqr = RTbinStats[idx][2];

                    //now calculate deltaRTs
                    for (String mass : RTLOESS.keySet()) {
                        LOESSRT.put(mass, RTLOESS.get(mass).applyAsDouble(msn.RT));
                    }
                    for (PeptideObj pep : msn.peptideObjects) {
                        if (pep == null) {
                            break;
                        }
                        //the curve of the peptide whose prediction pep.RT is (an ISF's parent)
                        double[] pepDeltaMasses = MassOffsetGroup.deltaMasses(pep.rtPeptide);
                        double finalDelta = Double.MAX_VALUE;
                        for (String mass : LOESSRT.keySet()) {
                            if (massOffsetGroup(mass).matches(pep.rtPeptide, pepDeltaMasses)) {
                                double delta = Math.abs(LOESSRT.get(mass) - pep.RT);
                                if (delta < finalDelta) {
                                    finalDelta = delta;
                                }
                            }
                        }
                        pep.deltaRTLOESSnormalized = finalDelta / binIqr;
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void setIMBinSizes(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }

                    //also set bin size, for use with uniform prior prob
                    int idx = (int) (msn.IM * Constants.IMbinMultiplier);
                    if (msn.peptideObjects.isEmpty()) {
                        msn.IMbinSize = IMbins[msn.getPeptideObject(1).charge - 1][idx].size();
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void calculateDeltaIMLOESSnormalized(ExecutorService executorService) throws ExecutionException, InterruptedException {
//        futureList.clear();
//
//        //iterate over this list of scan numbers
//        ArrayList<Integer> scanNums = new ArrayList<>();
//        for (int num : getScanNums()) {
//            scanNums.add(num);
//        }
//        for (int i = 0; i < Constants.numThreads; i++) {
//            int start = (int) (scanNumberObjects.size() * (long) i) / Constants.numThreads;
//            int end = (int) (scanNumberObjects.size() * (long) (i + 1)) / Constants.numThreads;
//            futureList.add(executorService.submit(() -> {
//                for (int j = start; j < end; j++) {
//                    MzmlScanNumber msn = null;
//                    try {
//                        msn = getScanNumObject(scanNums.get(j));
//                    } catch (FileParsingException e) {
//                        throw new RuntimeException(e);
//                    }
//
//                    //get stats based on experimental RT bin
//                    int idx = (int) (msn.IM * Constants.IMbinMultiplier);
//
//                    //now calculate deltaRTs
//                    for (PeptideObj pep : msn.peptideObjects) {
//                        if (pep == null) {
//                            break;
//                        }
//                        float binIqr = IMbinStats[pep.charge - 1][idx][2];
//                        double LOESSIM = IMLOESS.get(pep.charge - 1).invoke((double) msn.IM);
//                        //pep.deltaIMLOESSnormalized = Math.abs(LOESSIM - pep.IM) / binStd;
//                        pep.deltaIMLOESSnormalized = Math.abs(LOESSIM - pep.IM) / binIqr;
//                    }
//                }
//            }));
//        }
//        for (Future future : futureList) {
//            future.get();
//        }
    }

    public void setKernelDensities(ExecutorService executorService, String mode) throws ExecutionException, InterruptedException {
        if (mode.equals("RT")) {
            EmpiricalDist[] kernelDensities = RTFunctions.generateEmpiricalDist(RTbins);

            //long startTime = System.nanoTime();
            futureList.clear();

            //iterate over this list of scan numbers
            ArrayList<Integer> scanNums = new ArrayList<>();
            for (int num : getScanNums()) {
                scanNums.add(num);
            }
            Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
            for (int i = 0; i < Constants.numThreads; i++) {
                int finalI = i;
                futureList.add(executorService.submit(() -> {
                    for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                        MzmlScanNumber msn = null;
                        try {
                            msn = getScanNumObject(scanNums.get(j));
                        } catch (FileParsingException e) {
                            throw new RuntimeException(e);
                        }

                        for (PeptideObj pep : msn.peptideObjects) {
                            if (pep == null) {
                                break;
                            }
                            pep.RTprob = probability(msn.RT * Constants.RTbinMultiplier, pep.RT, kernelDensities);
                        }
                    }
                }));
            }
            for (Future future : futureList) {
                future.get();
            }
            //long endTime = System.nanoTime();
            //long duration = (endTime - startTime);
            //printInfo("Calculating RT probabilities took " + duration / 1000000 + " milliseconds");
        } else if (mode.equals("IM")) {
            EmpiricalDist[][] kernelDensities = new EmpiricalDist[IMFunctions.numCharges][];
            for (int c = 0; c < IMFunctions.numCharges; c++) {
                kernelDensities[c] = RTFunctions.generateEmpiricalDist(IMbins[c]);
            }

//            long startTime = System.nanoTime();
            futureList.clear();

            //iterate over this list of scan numbers
            ArrayList<Integer> scanNums = new ArrayList<>();
            for (int num : getScanNums()) {
                scanNums.add(num);
            }
            Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
            for (int i = 0; i < Constants.numThreads; i++) {
                int finalI = i;
                futureList.add(executorService.submit(() -> {
                    for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                        MzmlScanNumber msn = null;
                        try {
                            msn = getScanNumObject(scanNums.get(j));
                        } catch (FileParsingException e) {
                            throw new RuntimeException(e);
                        }

                        for (PeptideObj pep : msn.peptideObjects) {
                            if (pep == null) {
                                break;
                            }
                            pep.IMprob = probability(msn.IM * Constants.IMbinMultiplier, pep.IM, kernelDensities[pep.charge - 1]);
                        }
                    }
                }));
            }
            for (Future future : futureList) {
                future.get();
            }
//            long endTime = System.nanoTime();
//            long duration = (endTime - startTime);
//            printInfo("Calculating IM probabilities took " + duration / 1000000000 + " seconds");
        }
    }

    public void setLOESS(int regressionSize, String mode) throws FileParsingException {
        //setting up calibrations for each mass
        ArrayList<String> masses = new ArrayList<>();
        if (Constants.massesForLoessCalibration.isEmpty()) {
            masses.add("");
        } else {
            masses.addAll(Arrays.asList(Constants.massesForLoessCalibration.split(",")));
            masses.add("others");
        }

        if (mode.equals("RT")) {
            Object[] arraysAndPeptides = LoessUtilities.getArrays(this, regressionSize, mode, 0);
            expAndPredRTs = (HashMap<String, double[][]>) arraysAndPeptides[0];
            RTpeptides = (HashMap<String, ArrayList<String>>) arraysAndPeptides[1];

            //repeat this process for each mass shift group
            for (String mass : masses) {
                double[][] rts = expAndPredRTs.get(mass);

                //continue if insufficient PSMs
                if (rts == null) {
                    RTLOESS.put(mass, null);
                    continue;
                }

                //linear regression if too few points
                if (rts[0].length < minLoessRegressionSize) {
                    DoubleUnaryOperator RTLOESSentry = null;
                    if (rts[0].length >= minLinearRegressionSize) {
                        //get slope and intercept
                        float[] parameters = StatMethods.linearRegression(rts[0], rts[1]);

                        //create function class
                        //beta0 + beta1 * x
                        RTLOESSentry = new LinearEquation(parameters[1], parameters[0]).invoke();
                    }
                    RTLOESS.put(mass, RTLOESSentry);
                    continue;
                }

                HermiteSpline spline = FragAlignRegression.fit(rts[1], rts[0], null);
                if (spline == null) {
                    printWarn("RT regression failed" + (mass.isEmpty() ? "" : " for mass " + mass)
                            + ". Setting RT score to 0");
                    RTLOESS.put(mass, null);
                } else {
                    RTLOESS.put(mass, spline::invert);
                }
            }
        } else if (mode.equals("IM")) {
            for (int charge = 1; charge < IMFunctions.numCharges + 1; charge++) {
                Object[] arraysAndPeptides = LoessUtilities.getArrays(this, regressionSize, mode, charge);
                HashMap<String, double[][]> expAndPredIMs = (HashMap<String, double[][]>) arraysAndPeptides[0];
                HashMap<String, ArrayList<String>> peptideMap =
                        (HashMap<String, ArrayList<String>>) arraysAndPeptides[1];
                for (Map.Entry<String, ArrayList<String>> entry : peptideMap.entrySet()) {
                    if (!IMpeptides.containsKey(entry.getKey())) {
                        IMpeptides.put(entry.getKey(), new ArrayList<>());
                    }
                    ArrayList<String> peptides = IMpeptides.get(entry.getKey());
                    peptides.addAll(entry.getValue());
                    IMpeptides.put(entry.getKey(), peptides);
                }
                HashMap<String, DoubleUnaryOperator> IMLOESSmap = new HashMap<>();

                for (String mass : masses) {
                    double[][] ims = expAndPredIMs.get(mass);

                    //continue if insufficient PSMs
                    if (ims == null) {
                        IMLOESSmap.put(mass, null);
                        expAndPredIMsHashMap.put(charge, expAndPredIMs);
                        continue;
                    }

                    //linear regression if too few points
                    if (ims[0].length < minLoessRegressionSize) {
                        DoubleUnaryOperator IMLOESSentry = null;
                        if (ims[0].length > minLinearRegressionSize) {
                            //get slope and intercept
                            float[] parameters = StatMethods.linearRegression(ims[0], ims[1]);

                            //create function class
                            //beta0 + beta1 * x
                            IMLOESSentry = new LinearEquation(parameters[1], parameters[0]).invoke();
                            expAndPredIMsHashMap.put(charge, expAndPredIMs);
                        }
                        IMLOESSmap.put(mass, IMLOESSentry);
                        continue;
                    }

                    HermiteSpline spline = FragAlignRegression.fit(ims[0], ims[1], null);
                    if (spline == null) {
                        printWarn("IM regression failed" + (mass.isEmpty() ? "" : " for mass " + mass)
                                + " for charge " + charge + ". Setting IM score to 0");
                    } else {
                        expAndPredIMsHashMap.put(charge, expAndPredIMs);
                    }
                    IMLOESSmap.put(mass, spline);
                }
                IMLOESS.add(IMLOESSmap);
            }
        } else {
            throw new IllegalArgumentException("only choose RT or IM");
        }
    }

    public void setInverseLoess(ExecutorService executorService) throws ExecutionException, InterruptedException, IOException {
        int numIncrements = 10000;
        futureList.clear();
        // Use actual min/max RT across all scans rather than firstEntry/lastEntry, because
        // scanNumberObjects is sorted by scan number (not RT). For DIA-Tracer memory mzML files
        // scan numbers are not RT-ordered, so firstEntry/lastEntry would give wrong RT bounds.
        float minExpRT = Float.MAX_VALUE;
        float maxExpRT = -Float.MAX_VALUE;
        for (MzmlScanNumber msn : scanNumberObjects.values()) {
            if (msn.RT < minExpRT) minExpRT = msn.RT;
            if (msn.RT > maxExpRT) maxExpRT = msn.RT;
        }
        float increment = (maxExpRT - minExpRT) / (float) numIncrements;

        for (Map.Entry<String, DoubleUnaryOperator> entry : RTLOESS.entrySet()) {
            String mass = entry.getKey();
            DoubleUnaryOperator function = entry.getValue();
            if (function != null) {
                ConcurrentSkipListMap<Double, Double> map = new ConcurrentSkipListMap<>();

                Multithreader mt = new Multithreader(numIncrements, Constants.numThreads);
                for (int i = 0; i < Constants.numThreads; i++) {
                    int finalI = i;
                    float finalMinExpRT = minExpRT;
                    futureList.add(executorService.submit(() -> {
                        //reach this task's first x with the same additions a single loop over the whole grid
                        //makes, so the grid, and the curve, do not depend on Constants.numThreads
                        double x = finalMinExpRT;
                        for (int j = 0; j < mt.indices[finalI]; j++) {
                            x += increment;
                        }
                        for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                            double y = function.applyAsDouble(x);
                            //where the curve is flat, many x share one y. Keep the largest x, as a
                            //sequential loop would, rather than that of whichever task writes last
                            map.merge(y, x, Math::max);
                            x += increment;
                        }
                    }));
                }
                for (Future future : futureList) {
                    future.get();
                }
                irtToMinutes.put(mass, map);

                //write to file
                BufferedWriter writer = new BufferedWriter(new FileWriter(
                        Constants.outputDirectory + File.separator + mass + "_RTcalibration.txt"
                ));
                for (Map.Entry<Double, Double> datapoint : map.entrySet()) {
                    writer.write(datapoint.getKey() + "\t" + datapoint.getValue() + "\n");
                }
                writer.close();
            } else {
                irtToMinutes.put(mass, null);
            }
        }
    }

    public void getBestCalibratedRTs() {
        for (Map.Entry<String, double[][]> entry : expAndPredRTs.entrySet()) {
            String mass = entry.getKey();
            if (irtToMinutes.get(mass) != null) {
                double[][] RTs = entry.getValue();
                double[] calibratedRTs = new double[RTs[1].length];
                for (int i = 0; i < RTs[0].length; i++) {
                    calibratedRTs[i] = StatMethods.lookupInverse(irtToMinutes.get(mass), RTs[1][i]);
                }
                double[][] newValue = new double[2][];
                newValue[0] = RTs[0];
                newValue[1] = calibratedRTs;
                expAndPredRTsMinutes.put(mass, newValue);
            } else {
                expAndPredRTsMinutes.put(mass, null);
            }
        }
    }

    //this assumes min delta RT is the best method, but could also be average across mass calibration curves
    public void predictRTLOESS(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                HashMap<String, Double> LOESSRT = new HashMap<>();
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }
                    for (String mass : RTLOESS.keySet()) {
                        //if null
                        if (RTLOESS.get(mass) == null) {
                            continue;
                        }
                        LOESSRT.put(mass, RTLOESS.get(mass).applyAsDouble(msn.RT));
                    }
                    for (PeptideObj pep : msn.peptideObjects) {
                        if (pep == null) {
                            break;
                        }
                        //the curve of the peptide whose prediction pep.RT is (an ISF's parent)
                        double[] pepDeltaMasses = MassOffsetGroup.deltaMasses(pep.rtPeptide);
                        double finalDelta = 1000;
                        boolean isNone = true;
                        for (String mass : LOESSRT.keySet()) {
                            if (massOffsetGroup(mass).matches(pep.rtPeptide, pepDeltaMasses)) {
                                isNone = false;
                                double rt = LOESSRT.get(mass);
                                double delta = Math.abs(rt - pep.RT);
                                if (delta < finalDelta) {
                                    finalDelta = delta;
                                    pep.calibratedRT = rt;
                                    pep.predRTrealUnits = StatMethods.lookupInverse(irtToMinutes.get(mass), pep.RT);
                                    pep.deltaRTLOESS_real = Math.abs(msn.RT - pep.predRTrealUnits);
                                }
                            }
                        }
                        if (isNone) {
                            if (LOESSRT.isEmpty()) {
                                finalDelta = 0;
                                pep.deltaRTLOESS_real = 0;
                            } else {
                                pep.calibratedRT = LOESSRT.get("others");
                                finalDelta = Math.abs(pep.calibratedRT - pep.RT);
                                pep.predRTrealUnits = StatMethods.lookupInverse(irtToMinutes.get("others"), pep.RT);
                                pep.deltaRTLOESS_real = Math.abs(msn.RT - pep.predRTrealUnits);
                            }
                        }
                        pep.deltaRTLOESS = finalDelta;
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void predictIMLOESS(ExecutorService executorService) throws ExecutionException, InterruptedException {
        futureList.clear();

        //iterate over this list of scan numbers
        ArrayList<Integer> scanNums = new ArrayList<>();
        for (int num : getScanNums()) {
            scanNums.add(num);
        }
        Multithreader mt = new Multithreader(scanNumberObjects.size(), Constants.numThreads);
        for (int i = 0; i < Constants.numThreads; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                for (int j = mt.indices[finalI]; j < mt.indices[finalI + 1]; j++) {
                    MzmlScanNumber msn = null;
                    try {
                        msn = getScanNumObject(scanNums.get(j));
                    } catch (FileParsingException e) {
                        throw new RuntimeException(e);
                    }
                    for (PeptideObj pep : msn.peptideObjects) {
                        if (pep == null) {
                            break;
                        }

                        HashMap<String, DoubleUnaryOperator> ImChargeEntry = IMLOESS.get(pep.charge - 1);
                        HashMap<String, Double> LOESSIM = new HashMap<>();
                        for (String mass : ImChargeEntry.keySet()) {
                            //if null
                            if (ImChargeEntry.get(mass) == null) {
                                continue;
                            }
                            LOESSIM.put(mass, ImChargeEntry.get(mass).applyAsDouble(msn.IM));
                        }

                        double[] pepDeltaMasses = MassOffsetGroup.deltaMasses(pep.name);
                        double finalDelta = 0.5;
                        boolean isNone = true;
                        for (String mass : LOESSIM.keySet()) {
                            if (massOffsetGroup(mass).matches(pep.name, pepDeltaMasses)) {
                                isNone = false;
                                double im = LOESSIM.get(mass);
                                double delta = Math.abs(im - pep.IM);
                                if (delta < finalDelta) {
                                    finalDelta = delta;
                                }
                            }
                        }
                        if (isNone) {
                            if (!LOESSIM.isEmpty()) {
                                finalDelta = Math.abs(LOESSIM.get("others") - pep.IM);
                            }
                        }
                        //if still max value, make something that won't result in infinity, or just make init value 1
                        pep.deltaIMLOESS = finalDelta * 1000; //too many PSMs have delta IM so small that we need to multiply
                    }
                }
            }));
        }
        for (Future future : futureList) {
            future.get();
        }
    }

    public void clear() {
        scanNumberObjects.clear();
    }
}
