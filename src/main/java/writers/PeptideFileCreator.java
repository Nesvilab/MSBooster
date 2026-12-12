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

package writers;

import allconstants.Constants;
import jakarta.xml.bind.JAXBException;
import koinaclasses.KoinaModelCheck;
import koinaclasses.KoinaModelRegistry;
import koinaclasses.KoinaModelSpec;
import koinaclasses.KoinaPreCheck;
import mainsteps.MainClass;
import mainsteps.PinMzmlMatcher;
import allconstants.FragCastCharges;
import peptideptmformatting.PeptideFormatter;
import peptideptmformatting.PeptideSkipper;
import readers.datareaders.MzmlReader;
import readers.datareaders.PinReader;
import umich.ms.fileio.exceptions.FileParsingException;

import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

import static allconstants.ModelCollections.KoinaModels;
import static utils.Print.printError;
import static utils.Print.printInfo;

public class PeptideFileCreator {

    public static void createPeptideFile(PinMzmlMatcher pmm, String outfile, String modelFormat)
            throws IOException, InterruptedException, ExecutionException, FileParsingException { //pepXML or pin
        //diff versions based on submitting File[] or pinReader
        long startTime = System.nanoTime();
        File[] pinFiles = pmm.pinFiles;
        File[] mzmlFiles = pmm.mzmlFiles;

        //read in mzml files if needed
        for (int i = 0; i < mzmlFiles.length; i++) {
            if (pmm.mzmlReaders[i] == null) {
                pmm.mzmlReaders[i] = new MzmlReader(mzmlFiles[i].getCanonicalPath());
            }
        }

        //read in pin files
        //filter out redundant peptides
        //this step can reduce number of predictions needed to 1/3, decreasing prediction time
        Set<String> hSetHits = ConcurrentHashMap.newKeySet();
        //hSetHits is written out in its iteration order, and the predictions change slightly with the order
        //of the input file, so that order must not depend on how the threads reading the pin files
        //interleave: each pin file is read into its own set, and the sets go into hSetHits in pin file order.
        //Only this thread writes to hSetHits, but it stays a ConcurrentHashMap set, because its iteration
        //order is the order the input files have always had (a LinkedHashSet would reorder them)
        List<Set<String>> pinHits = new ArrayList<>();
        for (int i = 0; i < pinFiles.length; i++) {
            pinHits.add(new LinkedHashSet<>());
        }

        //the Koina models whose spec says so (KoinaModelSpec.singleThreadFormatting) and the alphapeptdeep format
        //give a mass the UniMod code already used for it in this run, if there is one
        //(PeptideFormatter.foundUnimods), so the code a peptide gets depends on the peptides formatted before it.
        //For these, read the pin files one at a time, in pin file order
        KoinaModelSpec koinaSpec = KoinaModelRegistry.find(modelFormat);
        boolean usesFoundUnimods = koinaSpec != null ? koinaSpec.singleThreadFormatting() :
                modelFormat.equals("alphapeptdeep");
        //what a Koina model is sent of the PSMs, and what is left out, counted over every pin
        KoinaPreCheck preCheck = koinaSpec != null ? new KoinaPreCheck(koinaSpec) : null;
        //the files of a default rescoring run, which says nothing about writing them; the other formats keep
        //their lines
        boolean quiet = modelFormat.equals("createFull") || modelFormat.equals("FragCast");

        if (!quiet) {
            printInfo("Creating input file for " + modelFormat);
        }
        List<Future> futureList = new ArrayList<>();
        ExecutorService executorService = usesFoundUnimods ? Executors.newSingleThreadExecutor() :
                MainClass.executorService;
        for (int i = 0; i < pinFiles.length; i++) {
            int finalI = i;
            futureList.add(executorService.submit(() -> {
                try {
                    File f = pinFiles[finalI];
                    File mzmlf = mzmlFiles[finalI];
                    Set<String> hits = pinHits.get(finalI);

                    String fileName = f.getCanonicalPath();
                    PinReader pin = new PinReader(fileName);
                    switch (modelFormat) {
                        case "pDeep2":
                            pin.createPDeep2List(hits);
                            break;
                        case "pDeep3":
                            pin.createPDeep3List(hits);
                            break;
                        case "DeepMSPeptide": //ignores charge and mods
                            pin.createDeepMSPeptideList(hits);
                            break;
                        case "DeepMSPeptideAll": //ignores charge and mods
                            pin.createDeepMSPeptideList(hits);
                            break;
                        case "Diann":
                            pin.createDiannList(hits);
                            break;
                        case "FragCast":
                            pin.createFragCastList(hits);
                            break;
                        case "Prosit":
                            pin.createPrositList(hits);
                            break;
                        case "PrositTMT":
                            pin.createPrositTMTList(hits);
                            break;
                        case "createFull":
                            pin.createFull(hits);
                            break;
                        case "alphapeptdeep":
                            pin.createAlphapeptdeepList(hits);
                            break;
                    }
                    if (preCheck != null) {
                        pin.createJSON(hits, preCheck);
                    }
                    pin.close();
                } catch (Exception e) {
                    e.printStackTrace();
                    System.exit(1);
                }
            }));
        }
        if (usesFoundUnimods) {
            //the tasks already submitted still run, then the thread ends
            executorService.shutdown();
        }
        //merge each pin file's set once its task is done, in pin file order, and let it go, so a set is not
        //held after it is merged
        for (int i = 0; i < futureList.size(); i++) {
            futureList.get(i).get();
            hSetHits.addAll(pinHits.get(i));
            pinHits.set(i, null);
        }
        if (!quiet) {
            printInfo(hSetHits.size() + " precursors for prediction");
        }
        if (preCheck != null) {
            preCheck.report(hSetHits.size());
            //a model that can take none of the PSMs ends the run here, before a request is written
            preCheck.requirePredictable(hSetHits.size());
        }

        //want to see what mods were assigned
        if (modelFormat.equals("alphapeptdeep")) {
            PeptideFormatter pf = new PeptideFormatter();
            printInfo(modelFormat + " input file creation found peptides with the following mods: " + pf.getAlphapeptdeepModsSet());
        } else if (usesFoundUnimods) {
            HashSet<String> unimodCodes = new HashSet<>();
            for (String hit : hSetHits) {
                String[] unimodSplit = hit.split(",")[0].split("UNIMOD:");
                if (unimodSplit.length > 1) {
                    for (int i = 1; i < unimodSplit.length; i++) {
                        String split = unimodSplit[i];
                        unimodCodes.add(split.split("]")[0]);
                    }
                }
            }
            printInfo(modelFormat + " using UniMod codes " + unimodCodes);
        }

        //write to file
        try {
            String filename = "";
            if (KoinaModels.contains(modelFormat)) {
                JSONWriter jw = new JSONWriter(modelFormat, hSetHits, true, KoinaModelCheck.batchSize(modelFormat));
                if (!Constants.usedKoina) {
                    filename = jw.write(true,
                            Constants.outputDirectory + File.separator + "jsonFiles",
                            MainClass.executorService);
                    Constants.usedKoina = true;
                } else {
                    filename = jw.write(false,
                            Constants.outputDirectory + File.separator + "jsonFiles",
                            MainClass.executorService);
                }
            } else {
                FileWriter myWriter;
                switch (modelFormat) {
                    case "pDeep2":
                        printInfo("Writing pDeep2 input file");
                        myWriter = new FileWriter(outfile);
                        myWriter.write("peptide" + "\t" + "modification" + "\t" + "charge\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "pDeep3":
                        printInfo("Writing pDeep3 input file");
                        myWriter = new FileWriter(outfile);
                        myWriter.write("raw_name" + "\t" + "scan" + "\t" + "peptide" + "\t" +
                                "modinfo" + "\t" + "charge\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "fineTune":
                        myWriter = new FileWriter(outfile);
                        myWriter.write("raw_name" + "\t" + "scan" + "\t" + "peptide" + "\t" +
                                "modinfo" + "\t" + "charge" + "\t" + "RTInSeconds\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "DeepMSPeptide":
                        printInfo("Writing DeepMSPeptide input file");
                        myWriter = new FileWriter(outfile);
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break; //no header
                    case "DeepMSPeptideAll":
                        printInfo("Writing DeepMSPeptideAll input file");
                        myWriter = new FileWriter(outfile);
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break; //no header
                    case "Diann":
                        printInfo("Writing DIA-NN input file");
                        if (hSetHits.size() > Constants.diannPeptidePredictionLimit) {
                            int numfiles = (int) Math.ceil((double) hSetHits.size() /
                                    (double) Constants.diannPeptidePredictionLimit);
                            Constants.splitPredInputFile = numfiles;
                            printInfo("Writing " + numfiles + " files to predict in batches");

                            int subFileIdx = 0;
                            int idx = 0;
                            int totalIdx = 0;
                            FileWriter totalWriter = new FileWriter(outfile);
                            totalWriter.write("peptide" + "\t" + "charge\n");
                            myWriter = new FileWriter(outfile + subFileIdx);
                            myWriter.write("peptide" + "\t" + "charge\n");
                            for (String hSetHit : hSetHits) {
                                myWriter.write(hSetHit + "\n");
                                totalWriter.write(hSetHit + "\n");
                                totalIdx++;
                                if (idx >= Constants.diannPeptidePredictionLimit) {
                                    myWriter.close();
                                    subFileIdx++;
                                    if (totalIdx != hSetHits.size()) {
                                        myWriter = new FileWriter(outfile + subFileIdx);
                                        myWriter.write("peptide" + "\t" + "charge\n");
                                    }
                                    idx = 0;
                                }
                                idx++;
                            }
                            myWriter.close();
                            totalWriter.close();
                        } else {
                            myWriter = new FileWriter(outfile);
                            myWriter.write("peptide" + "\t" + "charge\n");
                            for (String hSetHit : hSetHits) {
                                myWriter.write(hSetHit + "\n");
                            }
                            myWriter.close();
                        }
                        break;
                    case "FragCast":
                        //FragCast takes one precursor per line as peptide<TAB>charge. The charge is
                        //optional to FragCast - it expands rows that omit it across a charge range -
                        //so naming it is what keeps the library to the precursors actually searched.
                        //The peptides carry their mods as delta masses, which FragCast resolves
                        //against its full UniMod table: for rescoring as the PSM's key (getBase), for a
                        //library with the pin's n and c terminal markers (getLibraryInput). hSetHits is
                        //already "peptide<TAB>charge".
                        myWriter = new FileWriter(outfile);
                        myWriter.write(Boolean.TRUE.equals(Constants.createPredFileOnly)
                                ? "peptide" + "\t" + "charge" + "\t" + "proteins\n"
                                : "peptide" + "\t" + "charge\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        FragCastCharges.reportSkipped("PSMs");
                        break;
                    case "Prosit":
                        printInfo("Writing Prosit input file");
                        myWriter = new FileWriter(outfile);
                        myWriter.write("modified_sequence,collision_energy,precursor_charge\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "PrositTMT":
                        printInfo("Writing Prosit TMT input file");
                        myWriter = new FileWriter(outfile);
                        myWriter.write("modified_sequence,collision_energy,precursor_charge,fragmentation\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "alphapeptdeep":
                        printInfo("Writing alphapeptdeep input file");
                        myWriter = new FileWriter(outfile);
                        myWriter.write("sequence,mods,mod_sites,charge,nce,instrument,modified,proteins,is_decoy\n");
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                    case "createFull":
                        myWriter = new FileWriter(outfile);
                        for (String hSetHit : hSetHits) {
                            myWriter.write(hSetHit + "\n");
                        }
                        myWriter.close();
                        break;
                }

                if (Constants.modelSplit && modelFormat.equals("alphapeptdeep")) {
                    PepXMLDivider pxd = new PepXMLDivider(Constants.modelSplitNum);
                    pxd.dividePinPepxml(pmm.pinFiles, Constants.spectraRTPrefix + ".csv");
                }
            }

            if (!quiet) {
                long endTime = System.nanoTime();
                long duration = (endTime - startTime);
                printInfo(modelFormat + " input file generation took " + duration / 1000000 + " milliseconds");
            }
            if (KoinaModels.contains(modelFormat)) {
                printInfo("Input files in " + filename);
                Constants.JsonDirectory = filename;
            } else if (!quiet) {
                printInfo("Input file at " + outfile);
            }
            //return fasta; //save fasta for later
        } catch (IOException | JAXBException e) {
            printError("An error occurred");
            e.printStackTrace();
            System.exit(1);
            //return null;
        }
    }

    //give it a list of peptides to write instead of all peptides in pin file
    //writes spectraRT_full.tsv that has base peptide format
    public static void createPartialFile(String filePath, String currentModel,
                                  ArrayList<PeptideFormatter> peptideFormatters) throws IOException {
        FileWriter myWriter = new FileWriter(filePath);

        for (PeptideFormatter pf : peptideFormatters) {
            if (PeptideSkipper.skipPeptide(pf, currentModel)) {
                continue;
            }

            myWriter.write(pf.getBase() + "\t" + pf.getCharge() + "\n");
        }

        myWriter.close();
    }
}
