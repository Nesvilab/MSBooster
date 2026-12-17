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

package readers;

import allconstants.Constants;
import allconstants.FragmentIonConstants;
import mainsteps.MzmlScanNumber;
import peptideptmformatting.PeptideFormatter;
import predictions.PredictionEntry;
import predictions.PredictionEntryHashMap;
import readers.predictionreaders.LibraryPredictionMapper;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.DataInputStream;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileReader;
import java.io.FileWriter;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Future;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import utils.FatalException;

//TODO separate instances for when it functions like mzml vs prediction library
public class MgfFileReader implements LibraryPredictionMapper {
    //mgfFileReader can handle both single files and entire directories

    public ArrayList<String> filenames = new ArrayList<>();
    private PredictionEntryHashMap allPreds = new PredictionEntryHashMap();
    protected PredictionEntryHashMap allPredsHashMap = new PredictionEntryHashMap();
    public ConcurrentHashMap<Integer, MzmlScanNumber> scanNumberObjects = new ConcurrentHashMap<>();
    private final List<Future> futureList = new ArrayList<>(Constants.numThreads);

    private String returnString(char endChar, byte[] myData, int startInt) {
        int addInt = 0;
        while (!(myData[startInt + addInt] == endChar)) {
            addInt++;
        }
        byte[] byteArray = Arrays.copyOfRange(myData, startInt, startInt + addInt);
        return new String(byteArray);
    }

    private String returnString(char[] endChar, byte[] myData, int startInt) {
        int addInt = 0;
        while (!(myData[startInt + addInt] == endChar[0]) && !(myData[startInt + addInt] == endChar[1])) {
            addInt++;
        }
        byte[] byteArray = Arrays.copyOfRange(myData, startInt, startInt + addInt);
        return new String(byteArray);
    }

    private int returnAdd(char endChar, byte[] myData, int startInt) {
        int addInt = 0;
        while (!(myData[startInt + addInt] == endChar)) {
            addInt++;
        }
        return addInt;
    }

    //whether the line at startInt starts with prefix, which is ASCII
    private static boolean startsWith(byte[] myData, int startInt, String prefix) {
        if (startInt + prefix.length() > myData.length) {
            return false;
        }
        for (int i = 0; i < prefix.length(); i++) {
            if (myData[startInt + i] != prefix.charAt(i)) {
                return false;
            }
        }
        return true;
    }

    //this version for uncalibrated mgf acting as mzml
    public MgfFileReader(String file, boolean createScanNumObjects, ExecutorService executorService, String model) {
        try {
            //load allowed fragment ion types
            Set<String> ignoredFragmentIonTypesSet = FragmentIonConstants.makeIgnoredFragmentIonTypes();

            //add name
            filenames.add(file);

            //load data
            File myFile = new File(file);
            ArrayList<String> allPaths = new ArrayList<>();

            //potentially split data files if mgf is too big
            boolean delFiles = false;
            if (myFile.length() > Integer.MAX_VALUE) {
                int numSplits = (int) (myFile.length() / Integer.MAX_VALUE) + 2; //+2? to be safe

                delFiles = true;

                BufferedReader br = new BufferedReader(new FileReader(myFile));
                ArrayList<Integer> startLines = new ArrayList<>();
                String line;
                int lineNum = 0;
                while ((line = br.readLine()) != null) {
                    if (line.contains("BEGIN IONS")) {
                        startLines.add(lineNum);
                    }
                    lineNum += 1;
                }
                int[] splitPoints = new int[numSplits + 1];
                for (int i = 0; i < numSplits; i++) {
                    int indexer = i * startLines.size() / numSplits;
                    splitPoints[i] = startLines.get(indexer);
                }
                splitPoints[numSplits] = lineNum;
                br.close();

                //generate smaller sub files
                br = new BufferedReader(new FileReader(myFile));
                lineNum = 0;
                line = "";
                for (int split : Arrays.copyOfRange(splitPoints, 1, splitPoints.length)) {
                    String name = file.substring(0, file.length() - 4) + "tmp" + split + ".mgf";
                    BufferedWriter bw = new BufferedWriter(new FileWriter(name));
                    bw.write(line + "\n");
                    while ((line = br.readLine()) != null && lineNum < split) {
                        bw.write(line + "\n");
                        lineNum += 1;
                    }
                    lineNum += 1;
                    allPaths.add(name);
                    bw.close();
                }
            } else {
                allPaths.add(file);
            }

            for (String filePath : allPaths) {
                myFile = new File(filePath);

                byte[] data = new byte[(int) myFile.length()];
                DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(myFile), 1 << 24));
                in.read(data);
                in.close();
                if (delFiles) {
                    myFile.delete();
                }

                //removing comments
                //can we assume that comments means it's from timsTOF?
                for (byte b : data) {
                    if (b == 35) {
                        data = (new String(data, StandardCharsets.UTF_8)).replaceAll("#[^\r\n]*[\r\n]", "").trim()
                                .getBytes(StandardCharsets.UTF_8);
                        break;
                    }
                }
                //remove windows carriage return
                for (int i = 0; i < data.length; i++) {
                    if (data[i] == 13) {
                        if (data[i + 1] == 10) {
                            data = (new String(data, StandardCharsets.UTF_8)).replaceAll("\r\n", "\n").trim()
                                    .getBytes(StandardCharsets.UTF_8);
                            break;
                        }
                    }
                }

                //find where specific lines are
                int[] chunks = null;
                int ogNumThreads = Constants.numThreads;
                try {
                    chunks = new int[Constants.numThreads + 1];
                    chunks[0] = 0;
                    chunks[Constants.numThreads] = data.length;
                    int jump = data.length / Constants.numThreads;
                    for (int l = 1; l < Constants.numThreads; l++) {
                        int start = jump * l;
                        while (true) {
                            if (data[start] == '\n') {
                                if (new String(Arrays.copyOfRange(data, start + 1, start + 11)).equals("BEGIN IONS")) {
                                    chunks[l] = start + 12; //skip first BEGIN IONS
                                    break;
                                }
                            }
                            start++;
                        }
                    }
                } catch (Exception e) { //short mgf
                    Constants.numThreads = 1;
                    chunks = new int[Constants.numThreads + 1];
                    chunks[0] = 0;
                    chunks[1] = data.length;
                }

                //parallelize
                for (int i = 0; i < Constants.numThreads; i++) {
                    int finalI = i;
                    byte[] finalData = data;
                    int[] finalChunks = chunks;
                    futureList.add(executorService.submit(() -> {
                        int scanNum = 0;
                        //a chunk after the first starts past the BEGIN IONS of its first entry
                        boolean inEntry = finalI != 0 && finalChunks[finalI] < finalChunks[finalI + 1];
                        boolean titled = false; //the open entry has had its TITLE
                        StringBuilder sb = new StringBuilder();
                        float RT = 0;
                        float IM = 0;
                        String charge;
                        ArrayList<Float> intensities = new ArrayList<>(12000);
                        ArrayList<Float> mzs = new ArrayList<>(12000);
                        ArrayList<String> fragmentIonTypes = new ArrayList<>(12000);
                        ArrayList<Integer> isotopes = new ArrayList<>(12000);
                        int start = finalChunks[finalI];
                        int end = finalChunks[finalI + 1];
                        String line = "";

                        while (start < end - 11) {
                            switch (finalData[start]) {
                                case 'T': //TITLE
                                    if (!startsWith(finalData, start, "TITLE=")) { //Mascot's TOL, TOLU, TAXONOMY
                                        start += returnAdd('\n', finalData, start) + 1;
                                        break;
                                    }
                                    start += 6;
                                    int titleLength = returnAdd('\n', finalData, start);
                                    line = new String(finalData, start, titleLength);
                                    sb.append(line).append("|");

                                    if (createScanNumObjects) { //an experimental spectrum, numbered as MSFragger numbers it
                                        scanNum = scanNumber(file, line);
                                        titled = true;
                                        String title = line.trim();
                                        if (title.startsWith("Cmpd ")) { //timsTOF
                                            Matcher im = IM_IN_TITLE.matcher(title);
                                            if (im.find()) {
                                                IM = Float.parseFloat(im.group(1));
                                            }
                                        }
                                    }
                                    start += titleLength + 1;
                                    break;
                                case 'C': //CHARGE
                                    if (finalData[start + 1] == 'H') {
                                        start += 7;
                                    }
                                    charge = returnString('\n', finalData, start);
                                    charge = charge.replace("+", "");
                                    charge = charge.replace("-", "");
                                    sb.append(charge);
                                    start += returnAdd('\n', finalData, start) + 1;
                                    break;
                                case 'P': //PEPMASS or PEPTIDE, or Mascot's PFA, none of which is read
                                    start += returnAdd('\n', finalData, start) + 1;
                                    break;
                                case 'R': //RTINSECONDS
                                    if (finalData[start + 1] == 'T') {
                                        if (finalData[start + 4] == 'S') {
                                            start += 12;
                                            line = returnString('\n', finalData, start);
                                            RT = Float.parseFloat(line) / 60;
                                        } else {
                                            start += 3;
                                            line = returnString('\n', finalData, start);
                                            RT = Float.parseFloat(line);
                                        }
                                    } else {
                                        line = returnString('\n', finalData, start);
                                    }
                                    start += line.length() + 1;
                                    break;
                                case 'E': // END IONS
                                    if (!startsWith(finalData, start, "END IONS")) { //Mascot's ERRORTOLERANT
                                        start += returnAdd('\n', finalData, start) + 1;
                                        break;
                                    }
                                    start += 9;
                                    inEntry = false;
                                    //do create scanNumObj
                                    float[] mzArray = new float[mzs.size()];
                                    for (int h = 0; h < mzs.size(); h++) {
                                        mzArray[h] = mzs.get(h);
                                    }
                                    float[] intArray = new float[intensities.size()];
                                    for (int h = 0; h < intensities.size(); h++) {
                                        intArray[h] = intensities.get(h);
                                    }
                                    String[] fragmentArray = new String[fragmentIonTypes.size()];
                                    for (int h = 0; h < fragmentIonTypes.size(); h++) {
                                        fragmentArray[h] = fragmentIonTypes.get(h);
                                    }
                                    int[] isotopeArray = new int[isotopes.size()];
                                    for (int h = 0; h < isotopes.size(); h++) {
                                        isotopeArray[h] = isotopes.get(h);
                                    }
                                    if (createScanNumObjects) { //act as mzml
                                        if (!titled) {
                                            throw untitled(file);
                                        }
                                        titled = false;
                                        if (! scanNumberObjects.containsKey(scanNum)) {
                                            Integer[] indices = new Integer[mzArray.length];
                                            for (int j = 0; j < mzArray.length; j++) {
                                                indices[j] = j;
                                            }
                                            Arrays.sort(indices, (a, b) -> {
                                                float aValue = mzArray[a];
                                                float bValue = mzArray[b];
                                                return Float.compare(aValue, bValue);
                                            });
                                            float[] sortedMzArray = new float[mzArray.length];
                                            float[] sortedIntArray = new float[mzArray.length];

                                            for (int j = 0; j < mzArray.length; j++) {
                                                sortedMzArray[j] = mzArray[indices[j]];
                                                sortedIntArray[j] = intArray[indices[j]];
                                            }
                                            scanNumberObjects.put(scanNum, new MzmlScanNumber(scanNum, sortedMzArray, sortedIntArray, RT, IM));
                                        }
                                    } else { //act as predictions
                                        PredictionEntry newPred = new PredictionEntry(mzArray, intArray,
                                                new int[0], new int[0], fragmentArray);
                                        newPred.setRT(RT);
                                        newPred.setIM(IM);
                                        if (isotopeArray.length > 0) {
                                            newPred.isotopes = isotopeArray;
                                        }
                                        //convert title to base format
                                        String basePep = sb.toString();
                                        if (model.contains("pDeep")) {
                                            basePep = new PeptideFormatter(basePep,
                                                    basePep.split("\\|")[2], "pdeep3").getBaseCharge();
                                        }
                                        allPreds.put(basePep, newPred);
                                        sb.setLength(0);
                                    }

                                    //reset for next peptide/PSM
                                    mzs.clear();
                                    intensities.clear();
                                    fragmentIonTypes.clear();
                                    isotopes.clear();
                                    break;
                                case 'B': // BEGIN IONS
                                    start += 11;
                                    inEntry = true;
                                    break;
                                case '1': // 1/K0
                                    if (finalData[start + 1] == '/') {
                                        start += 5;
                                        line = returnString('\n', finalData, start);
                                        IM = Float.parseFloat(line);
                                    } else {
                                        line = returnString(new char[]{' ', '\t'}, finalData, start);
                                        float newMZ = Float.parseFloat(line);

                                        start += line.length() + 1;

                                        line = returnString('\n', finalData, start);
                                        //TODO: String[] lineSplit = line.split("[ \t]+");
                                        String[] lineSplit = line.split(" "); //for pdeep2 predictions, included space and fragment ion type
                                        if (lineSplit.length != 1) {
                                            if (! ignoredFragmentIonTypesSet.contains(lineSplit[1])) {
                                                fragmentIonTypes.add(lineSplit[1]);
                                                mzs.add(newMZ);
                                                intensities.add(Float.parseFloat(lineSplit[0]));
                                                if (lineSplit.length == 3) {
                                                    isotopes.add(Integer.valueOf(lineSplit[2]));
                                                }
                                            }
                                        } else {
                                            mzs.add(newMZ);
                                            intensities.add(Float.parseFloat(lineSplit[0]));
                                        }
                                    }
                                    start += line.length() + 1;
                                    break;
                                case '2': //if number, skip switch
                                case '3':
                                case '4':
                                case '5':
                                case '6':
                                case '7':
                                case '8':
                                case '9':
                                case '0':
                                    line = returnString(new char[]{' ', '\t'}, finalData, start);
                                    float newMZ = Float.parseFloat(line);

                                    start += line.length() + 1;

                                    line = returnString('\n', finalData, start);
                                    String[] lineSplit = line.split(" "); //for pdeep2 predictions, included space and fragment ion type
                                    if (lineSplit.length != 1) {
                                        if (! ignoredFragmentIonTypesSet.contains(lineSplit[1])) {
                                            fragmentIonTypes.add(lineSplit[1]);
                                            mzs.add(newMZ);
                                            intensities.add(Float.parseFloat(lineSplit[0]));
                                            if (lineSplit.length == 3) {
                                                isotopes.add(Integer.valueOf(lineSplit[2]));
                                            }
                                        }
                                    } else {
                                        mzs.add(newMZ);
                                        intensities.add(Float.parseFloat(lineSplit[0]));
                                    }
                                    start += line.length() + 1;
                                    break;
                                default: //USERNAME
                                    line = returnString('\n', finalData, start);
                                    start += line.length() + 1;
                                    break;
                            }
                        }

                        //last try to see if any remaining entries to add
                        float[] mzArray = new float[mzs.size()];
                        for (int h = 0; h < mzs.size(); h++) {
                            mzArray[h] = mzs.get(h);
                        }
                        float[] intArray = new float[intensities.size()];
                        for (int h = 0; h < intensities.size(); h++) {
                            intArray[h] = intensities.get(h);
                        }
                        String[] fragmentArray = new String[fragmentIonTypes.size()];
                        for (int h = 0; h < fragmentIonTypes.size(); h++) {
                            fragmentArray[h] = fragmentIonTypes.get(h);
                        }
                        int[] isotopeArray = new int[isotopes.size()];
                        for (int h = 0; h < isotopes.size(); h++) {
                            isotopeArray[h] = isotopes.get(h);
                        }
                        if (createScanNumObjects) { //act as mzml
                            //the file's last entry, whose END IONS the loop stops short of. There is none when
                            //the loop closed the chunk's last entry, or the file holds no entry
                            if (inEntry && !titled) {
                                throw untitled(file);
                            }
                            if (inEntry && ! scanNumberObjects.containsKey(scanNum)) {
                                Integer[] indices = new Integer[mzArray.length];
                                for (int j = 0; j < mzArray.length; j++) {
                                    indices[j] = j;
                                }
                                Arrays.sort(indices, (a, b) -> {
                                    float aValue = mzArray[a];
                                    float bValue = mzArray[b];
                                    return Float.compare(aValue, bValue);
                                });
                                float[] sortedMzArray = new float[mzArray.length];
                                float[] sortedIntArray = new float[mzArray.length];

                                for (int j = 0; j < mzArray.length; j++) {
                                    sortedMzArray[j] = mzArray[indices[j]];
                                    sortedIntArray[j] = intArray[indices[j]];
                                }
                                scanNumberObjects.put(scanNum, new MzmlScanNumber(scanNum, sortedMzArray, sortedIntArray, RT, IM));
                            }
                        } else { //act as predictions
                            PredictionEntry newPred = new PredictionEntry(mzArray, intArray,
                                    new int[0], new int[0], fragmentArray);
                            newPred.setRT(RT);
                            newPred.setIM(IM);
                            if (isotopeArray.length > 0) {
                                newPred.isotopes = isotopeArray;
                            }
                            //convert title to base format
                            String basePep = sb.toString();
                            if (model.contains("pDeep")) {
                                basePep = new PeptideFormatter(basePep,
                                        basePep.split("\\|")[2], "pdeep3").getBaseCharge();
                            }
                            allPreds.put(basePep, newPred);
                        }

                        //reset for next peptide/PSM
                        mzs.clear();
                        intensities.clear();
                        fragmentIonTypes.clear();
                        isotopes.clear();
                    }));
                }
                try {
                    for (Future future : futureList) {
                        future.get();
                    }
                } finally {
                    Constants.numThreads = ogNumThreads;
                }
            }
        } catch (Exception e) {
            FatalException fatal = FatalException.in(e);
            if (fatal != null) {
                throw fatal;
            }
            e.printStackTrace();
            System.exit(1);
        }
    }

    private static final Pattern CMPD_NUMBER = Pattern.compile("Cmpd[ \t]+([0-9]+)");
    private static final Pattern IM_IN_TITLE = Pattern.compile("1/K0=([0-9.]+)");

    /**
     * The scan number of an MGF spectrum, read from its TITLE as MSFragger's MGFReader reads it, so that it is the
     * ScanNr MSFragger wrote into the pin: N of a title that starts with "Cmpd N" (Bruker), else the third
     * '.'-separated field of a title with more than three (run.scan.scan.charge, as ProteoWizard writes it, also with
     * the File:"..." NativeID:"..." it may append).
     *
     * @throws FatalException naming the file and the title when the title holds no such number, on which MSFragger
     *                        stops too
     */
    public static int scanNumber(String file, String title) {
        String t = title.trim();
        try {
            if (t.startsWith("Cmpd ")) {
                Matcher m = CMPD_NUMBER.matcher(t);
                if (m.find()) {
                    return Integer.parseInt(m.group(1));
                }
            } else {
                String[] fields = t.split("\\.");
                if (fields.length > 3) {
                    return Integer.parseInt(fields[2]);
                }
            }
        } catch (NumberFormatException ignored) {
        }
        throw new FatalException("No scan number in the TITLE '" + t + "' of " + new File(file).getName()
                + ". MSFragger numbers an MGF spectrum by N in a TITLE that starts with 'Cmpd N', else by the third "
                + "'.'-separated field of the TITLE (run.scan.scan.charge)");
    }

    private static FatalException untitled(String file) {
        return new FatalException(new File(file).getName() + " has a spectrum without a TITLE line. MSFragger "
                + "numbers an MGF spectrum by its TITLE");
    }

    public PredictionEntryHashMap getPreds() {
        if (allPredsHashMap.isEmpty()) {
            allPredsHashMap.putAll(allPreds);
            allPreds.clear(); //no longer need concurrency
        }
        return allPredsHashMap;
    }
    public void setPreds(PredictionEntryHashMap preds) {
        allPreds = preds;
    }

    public void clear() {
        allPreds.clear();
        allPredsHashMap.clear();
        scanNumberObjects.clear();
        futureList.clear();
    }
}
