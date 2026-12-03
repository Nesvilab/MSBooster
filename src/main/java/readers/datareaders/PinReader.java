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
import allconstants.FragCastCharges;
import allconstants.NceConstants;
import koinaclasses.KoinaModelSpec;
import koinaclasses.KoinaPreCheck;
import org.apache.commons.lang3.ArrayUtils;
import peptideptmformatting.PTMhandler;
import peptideptmformatting.PeptideFormatter;
import umich.ms.fileio.exceptions.FileParsingException;
import utils.ProteinLabels;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStream;
import java.util.*;
import java.util.concurrent.ExecutionException;

import static utils.InstrumentUtils.mapInstrumentToModelSpecific;
import static utils.Print.printInfo;

public class PinReader {
    public String name; //used for resetting
    BufferedReader in;
    public String[] header;
    public String line;
    private String[] row;

    public final int scanNumIdx;
    final int labelIdx;
    final int rankIdx;
    public final int specIdx;
    public final int pepIdx;
    final int eScoreIdx;
    final int rtIdx;

    HashMap<String, Integer> idxMap = new HashMap<>();
    boolean calcEvalue = false;

    MzmlReader mzml;
    private int length = -1;
    public Double rtCutoff = Double.NaN;

    private static final Object lock = new Object(); // Create a lock object for synchronization

    public PinReader(String pin) throws IOException {
        name = pin;
        in = new BufferedReader(new FileReader(name));
        line = in.readLine();
        header = line.split("\t");

        //set column indices
        scanNumIdx = ArrayUtils.indexOf(header, "ScanNr");
        labelIdx = ArrayUtils.indexOf(header, "Label");
        rankIdx = ArrayUtils.indexOf(header, "rank");
        specIdx = ArrayUtils.indexOf(header, "SpecId");
        pepIdx = ArrayUtils.indexOf(header, "Peptide");
        rtIdx = ArrayUtils.indexOf(header, "retentiontime");
        if (Arrays.asList(header).contains("log10_evalue")) {
            eScoreIdx = ArrayUtils.indexOf(header, "log10_evalue"); //DDA
        } else {
            eScoreIdx = ArrayUtils.indexOf(header, "hyperscore"); //DIA
            calcEvalue = true;
        }
    }

    //reload from start
    public void reset() throws IOException {
        in.close(); //no-op when already closed; otherwise the replaced reader's file handle leaks
        in = new BufferedReader(new FileReader(name));
        String line = in.readLine();
    }

    //get next row ready
    //do not split line for parallel processes
    public boolean next(boolean splitLine) throws IOException {
        String l = in.readLine();
        if (l != null) {
            line = l;
            if (splitLine) {
                row = line.split("\t");
            }
            if (! rtCutoff.isNaN()) {
                return !(getRT() > rtCutoff);
            }
            return true;
        }
        row = line.split("\t");
        return false;
    }

    public void close() throws IOException {
        in.close();
    }

    public void attachMzml(MzmlReader mzml) {
        this.mzml = mzml;
    }

    /**
     * This row's protein labels in {@link ProteinLabels} form, or empty when the pin has no such
     * column. A pin without one still describes perfectly good peptides, so it should predict an
     * unlabelled library rather than fail: {@link #getColumn} would index at -1 and throw.
     *
     * <p>Normalised rather than passed through because MSFragger's pin terminates every entry with a
     * ';' - see {@link ProteinLabels} for what that costs a predicted library.
     *
     * <p>A pin may instead spread its protein IDs across extra tab-separated trailing columns (see
     * {@code PinWriter}), which the header does not name. Those are folded in too - reading only the
     * named column would drop every protein after the first and call a shared peptide proteotypic,
     * the same defect in the other direction. Only a {@code Proteins} column that ends the header can
     * carry them, so nothing else is ever swallowed.
     */
    private String proteinsOrEmpty() {
        final int colNum = idxMap.containsKey("Proteins")
                ? idxMap.get("Proteins")
                : ArrayUtils.indexOf(header, "Proteins");
        idxMap.put("Proteins", colNum);
        final String[] row = getRow();
        if (colNum < 0 || colNum >= row.length) {
            return "";
        }
        final int end = colNum == header.length - 1 ? row.length : colNum + 1;
        return ProteinLabels.normalize(Arrays.copyOfRange(row, colNum, end));
    }

    public String getColumn(String col) {
        int colNum;
        if (idxMap.containsKey(col)) {
            colNum = idxMap.get(col);
        } else {
            colNum = ArrayUtils.indexOf(header, col);
            idxMap.put(col, colNum);
        }
        return getRow()[colNum];
    }

    public int getLength() throws IOException { //works under the assumption that pin file ends with newline
        if (length == -1) {
                //https://stackoverflow.com/questions/453018/number-of-lines-in-a-file-in-java
            InputStream is = new BufferedInputStream(new FileInputStream(name));
            try {
                byte[] c = new byte[1024];

                int readChars = is.read(c);
                if (readChars == -1) {
                    // bail out if nothing to read
                }

                // make it easy for the optimizer to tune this loop
                int count = -1;
                while (readChars == 1024) {
                    for (int i = 0; i < 1024; ) {
                        if (c[i++] == '\n') {
                            ++count;
                        }
                    }
                    readChars = is.read(c);
                }

                // count remaining characters
                while (readChars != -1) {
                    for (int i = 0; i < readChars; ++i) {
                        if (c[i] == '\n') {
                            ++count;
                        }
                    }
                    readChars = is.read(c);
                }

                if (count <= 0) {
                    length = 0;
                    printInfo(name + " has 0 PSMs");
                } else {
                    length = count;
                    if (length == 1) {
                        printInfo(name + " has 1 PSM");
                    } else {
                        printInfo(name + " has " + length + " PSMs");
                    }
                }
            } finally {
                is.close();
            }
        }
        return length;
    }

    public String[] getRow() {return row;}

    public PeptideFormatter getPep() {
        String[] periodSplit = row[specIdx].split("\\.");
        return new PeptideFormatter(row[pepIdx], periodSplit[periodSplit.length - 1].split("_")[0], "pin");
    }

    public int getTD() {return Math.max(0, Integer.parseInt(row[labelIdx]));} //just leave as -1?

    public int getScanNum() {return Integer.parseInt(row[scanNumIdx]);}

    public int getRank() {
        return rankOf(row, rankIdx, specIdx);
    }

    /** A pin row's rank: the rank column, or the SpecId's "_<rank>" suffix when there is none. */
    public static int rankOf(String[] row, int rankIdx, int specIdx) {
        if (rankIdx >= 0 && rankIdx < row.length) {
            try {
                return Integer.parseInt(row[rankIdx]);
            } catch (NumberFormatException ignored) {}
        }
        String[] specIdxSplit = row[specIdx].split("_");
        return Integer.parseInt(specIdxSplit[specIdxSplit.length - 1]);
    }

    //public String getEScore() {return String.valueOf(Math.pow(10, Double.parseDouble(row[eScoreIdx])));}
    public String getEScore() {
        if (calcEvalue) {
            return String.valueOf(Math.exp(15.0 - Double.parseDouble(row[eScoreIdx])));
        } else {
            return String.valueOf(Math.pow(10, Double.parseDouble(row[eScoreIdx])));
        }
    }

    public float getRT() {return Float.parseFloat(row[rtIdx]);}

    //TODO: new algorithm?
    public void findWashGradientCutoff() throws IOException, FileParsingException {
        int bins = Constants.washGradientBins;
        //TODO read in RT directly from pin
        next(true);
        float minRT = getRT();
        float maxRT = 0;
        while (next(true)) {
            if (getRT() > maxRT) {
                maxRT = getRT();
            }
            if (getRT() < minRT) {
                minRT = getRT();
            }
        }
        reset();
        float RTrange = maxRT - minRT;

        int[] counts = new int[bins];
        while (next(true)) {
            int bin = Math.min(bins-1,Math.round(((mzml.getScanNumObject(getScanNum()).RT - minRT) / RTrange * bins)));
            counts[bin] += 1;
        }
        reset();
        int maxAt = 0;
        for (int i = 0; i < counts.length; i++) {
            maxAt = counts[i] > counts[maxAt] ? i : maxAt;
        }
        int zeroAt = -1;
        for (int i = maxAt + 1; i < counts.length; i++) {
            if (counts[i] == 0) {
                zeroAt = i;
                break;
            }
        }

        float cutoffRT = maxRT * 2;
        if (zeroAt != -1) {
            cutoffRT = minRT + zeroAt * RTrange / bins;
        } else {
            printInfo("Washing gradient not detected. If there is one, you can try increasing the parameter " +
                    "washGradientBins (default 100) or manually setting it with the parameter rtCutoff.");
        }

        rtCutoff = (double) cutoffRT;
        printInfo("Setting RT cutoff at " + rtCutoff);

        //edit length
        length = getLength();
    }

    public void createPDeep2List(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            hSetHits.add(pf.getStripped() + "\t" + pf.getMods() + "\t" + pf.getCharge());
        }
    }

    public void createPDeep3List(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            hSetHits.add("." + "\t" + "." + "\t" + pf.getStripped() + "\t" + pf.getMods() + "\t" + pf.getCharge());
        }
    }

    public void createDeepMSPeptideList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            hSetHits.add(getPep().getStripped());
        }
    }

    public void createDiannList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            hSetHits.add(pf.getDiann() + "\t" + pf.getCharge());
        }
    }

    //FragCast reads delta-mass peptides (e.g. C[57.0215]) and resolves them against its full UniMod
    //table, so feed it the base format rather than DIA-NN's (which is restricted to DIA-NN's mod set).
    //Naming the charge per row is what keeps the predicted library to the precursors the search
    //actually found: FragCast expands only the rows that leave it blank, across
    //--min-charge..--max-charge. A charge it cannot represent is left out rather than named, since
    //naming one is a hard error that would fail the whole prediction (see FragCastCharges).
    public void createFragCastList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            //Same guard the AlphaPeptDeep writer carries. It costs nothing while rescoring, where
            //keepDecoys is 1 and the decoys are the point, and is what keeps them out of a predicted
            //spectral library, where a run that asked for targets would otherwise get half decoys.
            if (Constants.keepDecoys == 0 && getTD() == 0) {
                continue;
            }
            if (FragCastCharges.canPredict(pf.getCharge())) {
                //The proteins column only goes in when the peptide file is being made for a library,
                //which is what createPredFileOnly means. FragCast fills ProteinId, AllMappedProteins
                //and Proteotypic from it, and the AlphaPeptDeep writer above carries it for the same
                //reason. Rescoring never reads those columns, so its input keeps the two it had.
                //A library's peptide also keeps the n and c its terminal mods are written after, which
                //FragCast carries into the library's ModifiedPeptideSequence (getLibraryInput).
                hSetHits.add(Boolean.TRUE.equals(Constants.createPredFileOnly)
                        ? pf.getLibraryInput() + "\t" + pf.getCharge() + "\t" + proteinsOrEmpty()
                        : pf.getBase() + "\t" + pf.getCharge());
            }
        }
    }

    public void createPrositList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            hSetHits.add(pf.getProsit(PTMhandler.prositAAMods) + "," + NceConstants.getNCE() + "," + pf.getCharge());
        }
    }

    public void createPrositTMTList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            hSetHits.add(pf.getProsit(PTMhandler.prositTmtAAMods) + "," + NceConstants.getNCE() + "," + pf.getCharge()
                    + "," + Constants.FragmentationType);
        }
    }

    public void createAlphapeptdeepList(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            if (Constants.keepDecoys == 0 && getTD() == 0) {
                continue;
            }
            //the same normalised list the FragCast writer gets: both backends read this column the
            //same way, so they must not be told two different things about the same pin
            hSetHits.add(pf.getStripped() + "," + pf.getAlphapeptdeepMods() + "," + pf.getModPositions() + "," +
                    pf.getCharge() + "," + NceConstants.getNCE() + "," + Constants.instrument + "," +
                    pf.getLibrarytsv() + "," + proteinsOrEmpty() + "," + -1 * (getTD() - 1));
        }
    }

    public void createFull(Set<String> hSetHits) throws IOException {
        while (next(true)) {
            PeptideFormatter pf = getPep();
            if (pf.cterm) {
                hSetHits.add(pf.getBase() + "cterm" + "\t" + pf.getCharge());
            } else {
                hSetHits.add(pf.getBase() + "\t" + pf.getCharge());
            }

            if (Constants.features.contains("peptideCounts")) {
                //the pin files are read in parallel, so a peptide's set is created atomically and is locked
                //while this run is added to it
                HashSet<String> peptideSet = Constants.peptideCounter.computeIfAbsent(pf.getStripped(),
                        k -> new HashSet<>());
                if (Float.valueOf(getColumn("hyperscore")) > 10) {
                    synchronized (peptideSet) {
                        peptideSet.add(name);
                    }
                }
            }
        }
    }

    /**
     * Adds this pin's precursors for a Koina model, as JSONWriter reads them: the peptide as the model is sent it,
     * charge, NCE, instrument and fragmentation as the model is sent them, and stripped length. The PSMs the model
     * cannot take are left out; preCheck counts them, and the mods left out of the peptides.
     */
    public void createJSON(Set<String> hSetHits, KoinaPreCheck preCheck) throws IOException {
        KoinaModelSpec spec = preCheck.spec();
        String nce = NceConstants.getCalibratedNCE(spec.name());
        String fragmentation = spec.fragmentationSentAs(Constants.FragmentationType);
        while (next(true)) {
            PeptideFormatter pf = getPep();
            String pep = preCheck.modelPeptide(pf);
            if (pep == null) {
                continue;
            }

            String instrument = mapInstrumentToModelSpecific(spec, pf.getCharge());
            String sb = pep + "," + pf.getCharge() + "," + nce + "," + instrument + "," + fragmentation + "," +
                    pf.getStripped().length();
            hSetHits.add(sb);
        }
    }

    public LinkedList[] getTopPSMs(int num, boolean charge2forIM) throws IOException {
        return getTopPSMs(num, charge2forIM, Collections.emptySet());
    }

    /**
     * @param excludedScanRanks "scan|rank" keys ({@link IsfAnnotation#key}) of PSMs that must not be
     *                          picked, such as in-source fragments, whose RT is borrowed from a parent
     */
    public LinkedList[] getTopPSMs(int num, boolean charge2forIM, Set<String> excludedScanRanks) throws IOException {
        LinkedList<PeptideFormatter> PSMs = new LinkedList<>();
        LinkedList<Integer> scanNums = new LinkedList<>();

        //quicker way of getting top NCE
        PriorityQueue<Float> topEscores = new PriorityQueue<>(num, (a, b) -> Float.compare(b, a));
        while (next(true)) {
            if (charge2forIM) {
                if (getColumn("charge_2").equals("0")) {
                    continue;
                }
            }
            if (isExcluded(excludedScanRanks)) {
                continue;
            }
            float escore = Float.parseFloat(getEScore());
            if (topEscores.size() < num) {
                topEscores.offer(escore);
            } else if (escore < topEscores.peek()) {
                topEscores.poll();
                topEscores.offer(escore);
            }
        }
        reset();
        if (topEscores.isEmpty()) {
            return new LinkedList[]{PSMs, scanNums};
        }
        float eScoreCutoff = topEscores.peek();

        while (next(true) && PSMs.size() < num) {
            if (charge2forIM) {
                if (getColumn("charge_2").equals("0")) {
                    continue;
                }
            }
            if (isExcluded(excludedScanRanks)) {
                continue;
            }
            float escore = Float.parseFloat(getEScore());
            if (escore <= eScoreCutoff) {
                PeptideFormatter pf = getPep(); //pf.getBaseCharge() + "," + pf.getDiann() + "," + pf.getStripped()
                PSMs.add(pf);
                scanNums.add(getScanNum());
            }
        }
        reset();
        return new LinkedList[]{PSMs, scanNums};
    }

    private boolean isExcluded(Set<String> excludedScanRanks) {
        return !excludedScanRanks.isEmpty() && excludedScanRanks.contains(IsfAnnotation.key(getScanNum(), getRank()));
    }

    public LinkedList[] getDecoyPSMs(int num) throws IOException {
        LinkedList<String> PSMs = new LinkedList<>();
        LinkedList<Integer> scanNums = new LinkedList<>();

        //quicker way of getting top NCE
        PriorityQueue<Float> topEscores = new PriorityQueue<>(num, (a, b) -> Float.compare(b, a));
        while (next(true)) {
            if (getTD() == 0) {
                float escore = Float.parseFloat(getEScore());
                if (topEscores.size() < num) {
                    topEscores.offer(escore);
                } else if (escore < topEscores.peek()) {
                    topEscores.poll();
                    topEscores.offer(escore);
                }
            }
        }
        reset();
        float eScoreCutoff = topEscores.peek();

        while (next(true) && PSMs.size() < num) {
            float escore = Float.parseFloat(getEScore());
            if ((escore <= eScoreCutoff) && (getTD() == 0)) {
                PeptideFormatter pf = getPep();
                PSMs.add(pf.getBaseCharge() + "," + pf.getDiann() + "," + pf.getStripped());
                scanNums.add(getScanNum());
            }
        }
        reset();
        return new LinkedList[]{PSMs, scanNums};
    }
}