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

import allconstants.Constants;
import readers.datareaders.IsfAnnotation;
import readers.datareaders.IsfPepXmlReader;
import readers.datareaders.MzmlReader;
import readers.datareaders.PinReader;
import umich.ms.datatypes.LCMSDataSubset;
import umich.ms.datatypes.scan.IScan;
import umich.ms.fileio.exceptions.FileParsingException;
import utils.FatalException;
import utils.InstrumentUtils;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ExecutionException;
import java.util.stream.Collectors;

import static mainsteps.MainClass.executorService;
import static utils.Print.printError;
import static utils.Print.printInfo;

public class PinMzmlMatcher {
    public File[] mzmlFiles;
    public File[] pinFiles;
    public MzmlReader[] mzmlReaders;
    //MSFragger's in-source fragment annotations per pin, parallel to pinFiles; read on first use
    private final List<Map<String, IsfAnnotation>> isfAnnotations;

    //mini method that assigns files to one of two pin file lists
    private void addPinFiles(String fileName,
                             ArrayList<String> pinFiles,
                             ArrayList<String> editedPinFiles) {
        if (fileName.toLowerCase().endsWith(".pin")) { //single file
            if (!fileName.endsWith("_" + Constants.editedPinSuffix + ".pin")) {
                pinFiles.add(fileName);
            } else {
                editedPinFiles.add(fileName);
            }
        }
    }

    /**
     * Files a spectrum file given by its path under the run names of the pin files it serves: its name without the
     * extension, and for an _uncalibrated.mzML also the name without that suffix; an _uncalibrated.mgf only under
     * the latter. Any other file is left out. The suffixes are compared with the file name, which can be shorter
     * than they are.
     */
    static void addSpectrumFile(Map<String, File> mzmlFileMap, File f) {
        String name = f.getName();
        String lowerName = name.toLowerCase();
        if (lowerName.endsWith("_uncalibrated.mzml")) {
            mzmlFileMap.put(name.substring(0, name.length() - 18), f);
            mzmlFileMap.put(name.substring(0, name.length() - 5), f);
        } else if (lowerName.endsWith(".mzml")) {
            mzmlFileMap.put(name.substring(0, name.length() - 5), f);
        } else if (lowerName.endsWith("_uncalibrated.mgf")) {
            mzmlFileMap.put(name.substring(0, name.length() - 17), f);
        } else if (lowerName.endsWith(".mgf")) {
            mzmlFileMap.put(name.substring(0, name.length() - 4), f);
        }
    }

    public PinMzmlMatcher(String mzmlElements, String pinElements)
            throws IOException, FileParsingException, ExecutionException, InterruptedException {
        //get pin files
        String[] allPinElements = pinElements.split(" ");
        ArrayList<String> pinFileList = new ArrayList<>();
        ArrayList<String> editedPinFileList = new ArrayList<>();
        for (String element : allPinElements) {
            File f = new File(element);
            if (f.isFile()) {
                addPinFiles(element, pinFileList, editedPinFileList);
            } else { //directory, but not recursive
                List<File> pinFilesCollection = Files.list(Paths.get(element))
                    .filter(Files::isRegularFile)
                    .filter(p -> p.getFileName().toString().toLowerCase().endsWith(".pin"))
                    .map(Path::toFile).collect(Collectors.toList());
                for (File file : pinFilesCollection) {
                    addPinFiles(file.getCanonicalPath(), pinFileList, editedPinFileList);
                }
            }
        }
        //need to look one level deeper
        if (pinFileList.isEmpty()) {
            printInfo("Looking one level deeper for pin files");
            for (String element : allPinElements) {
                File f = new File(element);
                if (!f.isFile()) {
                    List<File> dirCollection = Files.list(Paths.get(element))
                            .filter(Files::isDirectory)
                            .map(Path::toFile).collect(Collectors.toList());
                    for (File dir : dirCollection) {
                        List<File> pinFilesCollection = Files.list(Paths.get(dir.getCanonicalPath()))
                                .filter(Files::isRegularFile)
                                .filter(p -> p.getFileName().toString().toLowerCase().endsWith(".pin"))
                                .map(Path::toFile).collect(Collectors.toList());
                        for (File file : pinFilesCollection) {
                            addPinFiles(file.getCanonicalPath(), pinFileList, editedPinFileList);
                        }
                    }
                }
            }
        }

        //look for corresponding mzml files
        //can maybe allow uncalibrated.pin to look for uncalibrated.mzml
        String[] allMzmlDirectories = mzmlElements.split(" ");
        HashMap<String, File> mzmlFileMap = new HashMap<>();
        for (String element : allMzmlDirectories) {
            File f = new File(element);
            if (f.isFile()) {
                addSpectrumFile(mzmlFileMap, f);
            } else { //directory
                List<File> mzmlFilesCollection = Files.list(f.toPath())
                    .filter(Files::isRegularFile)
                    .filter(p -> p.getFileName().toString().toLowerCase().endsWith(".mzml"))
                    .map(Path::toFile).collect(Collectors.toList());
                for (File file : mzmlFilesCollection) {
                    if (file.getName().toLowerCase().contains("_uncalibrated.mzml")) {
                        mzmlFileMap.put(file.getName().substring(0, file.getName().length() - 18), file);
                    }
                    mzmlFileMap.put(file.getName().substring(0, file.getName().length() - 5), file);
                }

                mzmlFilesCollection = Files.list(f.toPath())
                    .filter(Files::isRegularFile)
                    .filter(p -> p.getFileName().toString().toLowerCase().endsWith(".mgf"))
                    .map(Path::toFile).collect(Collectors.toList());
                for (File file : mzmlFilesCollection) {
                    //editing if calibrated or uncalibrated in name
                    String mgfName = file.getName();
                    if (mgfName.toLowerCase().contains("_uncalibrated.mgf")) {
                        mgfName = mgfName.substring(0, mgfName.length() - 17);
                    }
                    if (! mzmlFileMap.containsKey(mgfName.substring(0, mgfName.length() - 4))) { //only want mzml
                        mzmlFileMap.put(mgfName.substring(0, mgfName.length() - 4), file);
                    }
                }
            }
        }

        //check that suffix specified by editedPin parameter is not in mzml file names
        for (String name : mzmlFileMap.keySet()) {
            if (name.contains(Constants.editedPinSuffix) && pinFileList.isEmpty() && !editedPinFileList.isEmpty()) {
                printError("Suffix '" + Constants.editedPinSuffix + "' cannot be used in the mzml/mgf file name. " +
                        "Please rename the files to exclude '" + Constants.editedPinSuffix + "' and rerun from the beginning of FragPipe, " +
                        "or if running on the command line, set --editedPinSuffix to another suffix");
                System.exit(1);
            }
        }

        //check if no pin files
        if (pinFileList.isEmpty()) {
            printInfo("No pin files to process. Continuing without MSBooster.");
            executorService.shutdown();
            System.exit(0);
        }

        //add files to array
        pinFileList.sort(String::compareToIgnoreCase);
        pinFiles = new File[pinFileList.size()];
        isfAnnotations = new ArrayList<>(Collections.nCopies(pinFiles.length, null));
        mzmlFiles = new File[pinFileList.size()];
        for (int i = 0; i < pinFiles.length; i++) {
            pinFiles[i] = new File(pinFileList.get(i));
            String baseName = pinFiles[i].getName().substring(0, pinFiles[i].getName().length() - 4);
            if (mzmlFileMap.containsKey(baseName)) {
                mzmlFiles[i] = mzmlFileMap.get(baseName);
            } else { //no matching mzml file
                throw new FatalException("No matching mzml/mgf file for " + baseName + ".pin, " +
                        "please check that provided mzml/mgf directories contain proper mzml/mgf files.");
            }
        }

        mzmlReaders = new MzmlReader[mzmlFiles.length];
        loadMzmlReaders();
        InstrumentUtils.getInstrument(mzmlReaders[0].scans);
        mzmlReaders[0].detectMassSpecType();
        mzmlReaders[0].setFragmentationTypeAndNCE();
    }

    private void loadMzmlReaders() throws IOException, FileParsingException, ExecutionException, InterruptedException {
        for (int j = 0; j < mzmlReaders.length; j++) {
            if (mzmlReaders[j] == null) {
                MzmlReader mzml = new MzmlReader(mzmlFiles[j].getCanonicalPath());
                if (j == 0) { //initialize first ms2 scan in first mzml so we can read in metadata
                    PinReader pin = new PinReader(pinFiles[j].getCanonicalPath());
                    if (pin.next(true)) {
                        mzml.getScanNumObject(pin.getScanNum());
                    } else if (mzml.scans == null) { //empty pin, MGF file
                        mzml.getScanNums();
                    } else { //empty pin
                        mzml.scans.loadData(LCMSDataSubset.STRUCTURE_ONLY);
                        IScan iscan = mzml.scans.getNextScanAtMsLevel(0, 2);
                        mzml.getScanNumObject(iscan.getNum());
                    }
                    pin.close();
                }
                mzmlReaders[j] = mzml;
            }
        }
    }

    /**
     * The in-source fragment annotations of {@code pinFiles[i]}, read from the pepXML beside it the
     * first time they are asked for, since both best-model selection and pin editing need them.
     */
    public synchronized Map<String, IsfAnnotation> isfAnnotations(int i) {
        if (isfAnnotations.get(i) == null) {
            isfAnnotations.set(i, IsfPepXmlReader.readForPin(pinFiles[i]));
        }
        return isfAnnotations.get(i);
    }
}
