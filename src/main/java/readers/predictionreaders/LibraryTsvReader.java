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

package readers.predictionreaders;

import allconstants.Constants;
import allconstants.FragmentIonConstants;
import com.google.common.collect.Multimap;
import peptideptmformatting.PeptideFormatter;
import predictions.PredictionEntry;
import predictions.PredictionEntryHashMap;
import umich.ms.fileio.filetypes.library.LibraryTsv;
import umich.ms.fileio.filetypes.library.Transition;
import utils.Multithreader;
import utils.ProgressReporter;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.*;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Future;

import static peptideptmformatting.PTMhandler.setUnimodObo;
import static peptideptmformatting.PTMhandler.withoutTerminalMarkers;
import static utils.Print.printInfo;
import static utils.Print.printWarn;

public class LibraryTsvReader implements LibraryPredictionMapper {

    public List<String> filenames = new ArrayList<>();
    private PredictionEntryHashMap allPreds = new PredictionEntryHashMap();
    protected PredictionEntryHashMap allPredsHashMap = new PredictionEntryHashMap();

    public LibraryTsvReader(String file, ExecutorService executorService, String format) throws Exception {
        this(file, executorService, format, new HashSet<>());
    }

    public LibraryTsvReader(String file, ExecutorService executorService, String format, HashSet<String> allowedPrecursors) throws Exception {
        filenames.add(file);
        printInfo("Reading " + file);
        setUnimodObo();
        LibraryTsv libraryTsv = new LibraryTsv(Constants.unimodObo);
        Path library = Paths.get(file);
        Path readable = readableByBatmassIo(library);
        Multimap<String, Transition> transitions;
        try {
            transitions = libraryTsv.read(readable);
        } finally {
            if (readable != library) {
                Files.deleteIfExists(readable);
            }
        }

        try {
            Set<String> ignoredFragmentIonTypesSet = FragmentIonConstants.makeIgnoredFragmentIonTypes();

            List<Future> futureList = new ArrayList<>(Constants.numThreads);
            String[] transitionKeys = transitions.keySet().toArray(new String[0]);
            ProgressReporter pr = new ProgressReporter(transitionKeys.length);
            Multithreader mt = new Multithreader(transitionKeys.length, Constants.numThreads);

            for (int j = 0; j < Constants.numThreads; j++) {
                int finalJ = j;
                futureList.add(executorService.submit(() -> {
                    for (int k = mt.indices[finalJ]; k < mt.indices[finalJ + 1]; k++) {
                        Collection<Transition> tt = transitions.get(transitionKeys[k]);
                        for (Transition t : tt) {
                            String peptide = t.peptide.getUnimodPeptide(false, libraryTsv.massSiteUnimodTable,
                                            null, null, null, '[', ']')
                                    .replaceFirst("^n", "");
                            String charge = t.peptideCharge + "";
                            String basePep = new PeptideFormatter(peptide, charge, format).getBaseCharge(); //format is unimod.obo

                            //only read in precursors in the pin files
                            if (!allowedPrecursors.isEmpty()) {
                                if (!allowedPrecursors.contains(basePep)) {
                                    continue;
                                }
                            }

                            float[] mzArray = new float[t.fragments.length];
                            float[] intArray = new float[t.fragments.length];
                            String[] fragmentIonTypes = new String[t.fragments.length];
                            int[] fragNums = new int[t.fragments.length];
                            int[] fragCharges = new int[t.fragments.length];
                            for (int i = 0; i < t.fragments.length; i++) { //might need to decrease array length if removing some fragments
                                if (!ignoredFragmentIonTypesSet.contains(t.fragments[i].type + "")) {
                                    mzArray[i] = t.fragments[i].mz;
                                    intArray[i] = t.fragments[i].intensity;
                                    fragmentIonTypes[i] = t.fragments[i].type + "";
                                    fragNums[i] = t.fragments[i].ordinal;
                                    fragCharges[i] = t.fragments[i].charge;
                                }
                            }

                            PredictionEntry newPred = new PredictionEntry(mzArray, intArray, fragNums, fragCharges, fragmentIonTypes);
                            newPred.setRT(t.normalizedRetentionTime);
                            newPred.setIM(t.precursorIonMobility);
                            allPreds.put(basePep, newPred);
                        }
                        pr.progress();
                    }
                }));
            }

            for (Future future : futureList) {
                future.get();
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.exit(1);
        }
    }

    /**
     * The library for batmass-io to read: {@code library} itself, or a copy of it when batmass-io would misread one
     * of its modified sequences. batmass-io reads a C-term mod only right after the last residue, as
     * PEPTIDEK(UniMod:2), and reads the letters of one after a marker - the c of PEPTIDEKc(UniMod:2), or an older
     * library's '_' or '.' - as residues (PEPTIDEKUM), so the copy takes every sequence's markers out
     * (PTMhandler.withoutTerminalMarkers). A marker before an N-term mod, n, '_' or '.', it reads, and an N-term
     * mod without one it reads as one too (LibraryTsv.unifyTermini). It also reads one mod per residue
     * or terminus: of PEPTIDEK[+114.0429][-0.9840], whose C-term mod follows a mod of the last residue, it drops the
     * second and keys the precursor as PEPTIDEK[+114.0429], so that precursor's PSMs could be given this one's
     * prediction; of PEPTIDEK(UniMod:121)(UniMod:2) it reads the letters of the second as residues. The copy leaves
     * out a sequence with two mods in a row, marked or not, so its precursor gets no prediction rather than
     * another's. The copy is beside the library, under a fixed name, as LibraryTsvReducer's is.
     */
    private static Path readableByBatmassIo(Path library) throws IOException {
        int modifiedIdx;
        try (BufferedReader reader = new BufferedReader(new FileReader(library.toFile()), 1 << 24)) {
            String header = reader.readLine();
            if (header == null) {
                return library;
            }
            //the columns batmass-io reads the modified sequence from
            List<String> columns = Arrays.asList(header.split("\t", -1));
            modifiedIdx = columns.contains("ModifiedPeptideSequence") ?
                    columns.indexOf("ModifiedPeptideSequence") : columns.indexOf("ModifiedPeptide");
            if (modifiedIdx < 0) {
                return library;
            }
            boolean misread = false;
            String line;
            while (!misread && (line = reader.readLine()) != null) {
                String modifiedSequence = column(line, modifiedIdx);
                misread = marksCtermMod(modifiedSequence) || hasTwoModsInARow(modifiedSequence);
            }
            if (!misread) {
                return library;
            }
        }

        Path whole = library.toAbsolutePath();
        Path copy = whole.resolveSibling(whole.getFileName().toString().replaceFirst("\\.tsv$", "") +
                "_unmarked.tsv");
        printInfo("Writing " + copy.getFileName() + ", with no marker before a terminal mod and no peptide " +
                "with two mods in a row");
        Set<String> leftOut = new HashSet<>();
        try (BufferedReader reader = new BufferedReader(new FileReader(library.toFile()), 1 << 24);
             BufferedWriter writer = new BufferedWriter(new FileWriter(copy.toFile()), 1 << 24)) {
            writer.write(reader.readLine());
            writer.write("\n");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] ss = line.split("\t", -1);
                if (ss.length > modifiedIdx) {
                    if (hasTwoModsInARow(ss[modifiedIdx])) {
                        leftOut.add(ss[modifiedIdx]);
                        continue;
                    }
                    ss[modifiedIdx] = withoutTerminalMarkers(ss[modifiedIdx]);
                }
                writer.write(String.join("\t", ss));
                writer.write("\n");
            }
        }
        if (!leftOut.isEmpty()) {
            printWarn(leftOut.size() + " modified sequences of " + library.getFileName() +
                    " have two mods in a row on one residue or terminus, such as " + leftOut.iterator().next() +
                    ", which batmass-io cannot read. They get no prediction.");
        }
        return copy;
    }

    //whether a modified sequence has two mods in a row, a marker between them or not, as
    //PEPTIDEK(UniMod:121)c(UniMod:2), PEPTIDEK(UniMod:121)_(UniMod:2), PEPTIDEK[+114.0429][-0.984] and
    //PEPM(UniMod:35)(UniMod:7)TIDEK do
    private static boolean hasTwoModsInARow(String modifiedSequence) {
        for (int i = 0; i < modifiedSequence.length(); i++) {
            char c = modifiedSequence.charAt(i);
            if (c == ')' || c == ']') {
                int next = i + 1;
                if (next < modifiedSequence.length() && isCtermMarker(modifiedSequence.charAt(next))) {
                    next++;
                }
                if (next < modifiedSequence.length() &&
                        (modifiedSequence.charAt(next) == '(' || modifiedSequence.charAt(next) == '[')) {
                    return true;
                }
            }
        }
        return false;
    }

    //whether a modified sequence writes its C-term mod after a marker, as PEPTIDEKc(UniMod:2), PEPTIDEKc[-12.3456],
    //PEPTIDEK_(UniMod:2) and PEPTIDEK.[-0.984] do
    private static boolean marksCtermMod(String modifiedSequence) {
        if (!modifiedSequence.endsWith(")") && !modifiedSequence.endsWith("]")) {
            return false;
        }
        int open = Math.max(modifiedSequence.lastIndexOf('('), modifiedSequence.lastIndexOf('['));
        return open > 1 && isCtermMarker(modifiedSequence.charAt(open - 1));
    }

    //whether a character written right before a C-term mod is its marker: the c of the FragPipe notation, or an
    //older library's '_' or '.'
    private static boolean isCtermMarker(char c) {
        return c == 'c' || c == '_' || c == '.';
    }

    //column idx of a tab-separated line, or "" if the line has fewer columns
    private static String column(String line, int idx) {
        int start = 0;
        for (int i = 0; i < idx; i++) {
            start = line.indexOf('\t', start) + 1;
            if (start == 0) {
                return "";
            }
        }
        int end = line.indexOf('\t', start);
        return end < 0 ? line.substring(start) : line.substring(start, end);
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
    }
}
