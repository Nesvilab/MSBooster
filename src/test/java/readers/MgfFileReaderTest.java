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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import allconstants.Constants;
import allconstants.NceConstants;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import mainsteps.MzmlScanNumber;
import mainsteps.PinMzmlMatcher;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import readers.datareaders.MzmlReader;
import utils.FatalException;

/**
 * An MGF spectrum takes the number MSFragger gives it (MGFReader), which is the ScanNr of its pin rows: N of a TITLE
 * that starts with "Cmpd N", else the third '.'-separated field of the TITLE. A TITLE without one stops the run, as
 * it stops MSFragger.
 */
class MgfFileReaderTest {

    @TempDir
    Path dir;

    private int threads;
    private String instrument;
    private String fragmentationType;
    private Map<String, String> mzmlNCEs;
    private ExecutorService executor;

    @BeforeEach
    void setUp() {
        threads = Constants.numThreads;
        instrument = Constants.instrument;
        fragmentationType = Constants.FragmentationType;
        mzmlNCEs = new HashMap<>(NceConstants.mzmlNCEs);
        executor = Executors.newFixedThreadPool(4);
    }

    @AfterEach
    void tearDown() {
        Constants.numThreads = threads;
        Constants.instrument = instrument;
        Constants.FragmentationType = fragmentationType;
        NceConstants.mzmlNCEs.clear();
        NceConstants.mzmlNCEs.putAll(mzmlNCEs);
        executor.shutdownNow();
    }

    private Path write(String mgf) throws Exception {
        Path path = dir.resolve("run.mgf");
        Files.write(path, mgf.getBytes(StandardCharsets.UTF_8));
        return path;
    }

    @Test
    void titlesAreNumberedAsMsFraggerNumbersThem() {
        assertEquals(1234, MgfFileReader.scanNumber("f.mgf", "run.1234.1234.2"));
        assertEquals(1234, MgfFileReader.scanNumber("f.mgf",
                "run.1234.1234.2 File:\"run.raw\", NativeID:\"controllerType=0 controllerNumber=1 scan=1234\""));
        assertEquals(1234, MgfFileReader.scanNumber("f.mgf", "run.1234.1234.2.dta"));
        assertEquals(1234, MgfFileReader.scanNumber("f.mgf", "  run.1234.1234.2  "));
        assertEquals(17, MgfFileReader.scanNumber("f.mgf", "Cmpd 17, +MSn(500.2500), 10.1 min"));
        assertEquals(17, MgfFileReader.scanNumber("f.mgf", "Cmpd \t17, +MSn(500.2500), 10.1 min"));
        // the third field, as MSFragger reads it, also when the run name holds a dot
        assertEquals(5, MgfFileReader.scanNumber("f.mgf", "my.run.5.5.2"));
    }

    @Test
    void aTitleWithoutAScanNumberStopsTheRun() {
        for (String title : new String[]{"spectrum_two", "run.5.2", "a.b.c.5.5.2", "", "Cmpd x", "Cmpd\t17, x"}) {
            FatalException e = assertThrows(FatalException.class, () -> MgfFileReader.scanNumber("f.mgf", title));
            assertTrue(e.getMessage().contains("f.mgf") && e.getMessage().contains("'" + title + "'"),
                    e.getMessage());
        }
    }

    @Test
    void everySpectrumKeepsItsOwnNumberAcrossThreads() throws Exception {
        List<Integer> scans = new ArrayList<>();
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < 3000; i++) {
            int scan = 100 + 3 * i; // not the position, so a position-based number would miss
            scans.add(scan);
            sb.append("BEGIN IONS\nTITLE=run.").append(scan).append('.').append(scan)
                    .append(".2 File:\"run.raw\", NativeID:\"controllerType=0 controllerNumber=1 scan=").append(scan)
                    .append("\"\nRTINSECONDS=").append(60 * i).append("\nPEPMASS=500.25 1000\nCHARGE=2+\n")
                    .append(100 + i % 7).append(".1 10\n300.2 20\nEND IONS\n");
        }
        for (String newline : new String[]{"\n", "\r\n"}) {
            Path mgf = write(sb.toString().replace("\n", newline));
            for (int t : new int[]{1, 4, 7}) {
                Constants.numThreads = t;
                MgfFileReader reader = new MgfFileReader(mgf.toString(), true, executor, "");
                assertEquals(new TreeSet<>(scans), new TreeSet<>(reader.scanNumberObjects.keySet()), t + " threads");
                assertEquals(2, reader.scanNumberObjects.get(100).expMZs.length);
                assertEquals(2, reader.scanNumberObjects.get(100 + 3 * 2999).expMZs.length);
                assertEquals(2999f, reader.scanNumberObjects.get(100 + 3 * 2999).RT);
            }
        }
    }

    @Test
    void mascotHeaderAndEntryLinesAreNotTakenForTitleOrEndIons() throws Exception {
        String mgf = "COM=Mascot search\nCLE=Trypsin\nDB=SwissProt\nERRORTOLERANT=1\nFORMAT=Mascot generic\n"
                + "ITOL=0.5\nITOLU=Da\nMASS=Monoisotopic\nMODS=Carbamidomethyl (C)\nTAXONOMY=All entries\n"
                + "TOL=10\nTOLU=ppm\nUSERNAME=someone\nCHARGE=2+ and 3+\nPFA=1\n\n"
                + "BEGIN IONS\nTITLE=run.7.7.2\nTOL=20\nTOLU=ppm\nPEPMASS=500.25 1000\nCHARGE=2+\nRTINSECONDS=120\n"
                + "100.1 10\n300.2 20\nEND IONS\n\n"
                + "BEGIN IONS\nTITLE=run.9.9.3\nPEPMASS=600.25\nTOL=1\nCHARGE=3+\nTOLU=Da\nRTINSECONDS=180\n"
                + "150.1 10\n250.2 20\n350.3 30\nEND IONS\n";
        Path path = write(mgf);
        for (int t : new int[]{1, 2}) {
            Constants.numThreads = t;
            MgfFileReader reader = new MgfFileReader(path.toString(), true, executor, "");
            assertEquals(Set.of(7, 9), reader.scanNumberObjects.keySet(), t + " threads");
            MzmlScanNumber seven = reader.scanNumberObjects.get(7);
            assertEquals(2, seven.expMZs.length);
            assertEquals(2f, seven.RT);
            MzmlScanNumber nine = reader.scanNumberObjects.get(9);
            assertEquals(3, nine.expMZs.length);
            assertEquals(3f, nine.RT);
        }
    }

    @Test
    void aBrukerTitleGivesItsCompoundNumberAndIonMobility() throws Exception {
        Path path = write("BEGIN IONS\nTITLE=Cmpd 17, +MSn(500.2500), 10.1 min, 1/K0=0.95\nRTINSECONDS=606\n"
                + "CHARGE=2+\n100.1 10\nEND IONS\n");
        MgfFileReader reader = new MgfFileReader(path.toString(), true, executor, "");
        assertEquals(Set.of(17), reader.scanNumberObjects.keySet());
        assertEquals(0.95f, reader.scanNumberObjects.get(17).IM);
    }

    @Test
    void anUnreadableTitleStopsTheRead() throws Exception {
        Path mgf = write("BEGIN IONS\nTITLE=run.1.1.2\nCHARGE=2+\n100.1 10\nEND IONS\n"
                + "BEGIN IONS\nTITLE=spectrum_two\nCHARGE=2+\n100.1 10\nEND IONS\n");
        Constants.numThreads = 4; //too many for two spectra: the read falls back to one thread, then restores it
        FatalException e = assertThrows(FatalException.class, () -> new MgfFileReader(mgf.toString(), true, executor, ""));
        assertTrue(e.getMessage().contains("spectrum_two") && e.getMessage().contains("run.mgf"), e.getMessage());
        assertEquals(4, Constants.numThreads);
    }

    @Test
    void aSpectrumWithoutATitleStopsTheRead() throws Exception {
        String titled = "BEGIN IONS\nTITLE=run.1.1.2\nCHARGE=2+\n100.1 10\nEND IONS\n";
        String untitled = "BEGIN IONS\nCHARGE=2+\nRTINSECONDS=60\n100.1 10\nEND IONS\n";
        for (String mgf : new String[]{untitled + titled, titled + untitled, untitled}) {
            Path path = write(mgf);
            Constants.numThreads = 1;
            FatalException e = assertThrows(FatalException.class,
                    () -> new MgfFileReader(path.toString(), true, executor, ""));
            assertTrue(e.getMessage().contains("run.mgf") && e.getMessage().contains("TITLE"), e.getMessage());
        }
    }

    @Test
    void anEmptyFileHasNoSpectrum() throws Exception {
        Path mgf = write("");
        assertTrue(new MgfFileReader(mgf.toString(), true, executor, "").scanNumberObjects.isEmpty());
    }

    @Test
    void aPredictionTitleIsNotNumbered() throws Exception {
        Path mgf = write("BEGIN IONS\nTITLE=PEPTIDEK\nCHARGE=2\nRT=30.5\n100.1 10\nEND IONS\n");
        Constants.numThreads = 1;
        MgfFileReader reader = new MgfFileReader(mgf.toString(), false, executor, "");
        assertEquals(Set.of("PEPTIDEK|2"), reader.getPreds().keySet());
    }

    @Test
    void anMgfIsReadThroughMgfFileReaderAndAMissingScanIsAnError() throws Exception {
        Path mgf = write("BEGIN IONS\nTITLE=run.7.7.2\nRTINSECONDS=120\nCHARGE=2+\n100.1 10\nEND IONS\n");
        MzmlReader reader = new MzmlReader(mgf.toString());
        assertEquals(2f, reader.getScanNumObject(7).RT);
        assertEquals(0d, reader.getScanNumObject(7).ms2LowerLimit);
        assertEquals(Double.MAX_VALUE, reader.getScanNumObject(7).ms2UpperLimit);
        FatalException e = assertThrows(FatalException.class, () -> reader.getScanNumObject(8));
        assertEquals("run.mgf has no spectrum numbered 8, which the pin names as a ScanNr", e.getMessage());
        reader.detectMassSpecType();
        reader.createScanNumObjects(executor);
        assertEquals(Set.of(7), reader.getScanNums());
    }

    @Test
    void anMgfThatCannotBeReadSaysWhyEachTimeItIsAskedFor() throws Exception {
        Path mgf = write("BEGIN IONS\nTITLE=spectrum_one\nCHARGE=2+\n100.1 10\nEND IONS\n");
        MzmlReader reader = new MzmlReader(mgf.toString());
        for (int i = 0; i < 2; i++) {
            FatalException e = assertThrows(FatalException.class, () -> reader.getScanNumObject(1));
            assertTrue(e.getMessage().contains("spectrum_one"), e.getMessage());
        }
    }

    @Test
    void aPinIsMatchedToTheMgfOfItsRun() throws Exception {
        Path mgf = write("BEGIN IONS\nTITLE=run.7.7.2\nRTINSECONDS=120\nCHARGE=2+\n100.1 10\nEND IONS\n");
        Path pin = dir.resolve("run.pin");
        Files.write(pin, ("SpecId\tLabel\tScanNr\tExpMass\tretentiontime\trank\tlog10_evalue\thyperscore\tPeptide\tProteins\n"
                + "run.7.7.2_1\t1\t7\t998.5\t2.0\t1\t-5\t30\tK.PEPTIDEK.A\tsp|P1|X\n").getBytes(StandardCharsets.UTF_8));
        PinMzmlMatcher matcher = new PinMzmlMatcher(dir.toString(), pin.toString());
        assertEquals(mgf.toFile().getCanonicalFile(), matcher.mzmlFiles[0].getCanonicalFile());
        assertEquals(2f, matcher.mzmlReaders[0].getScanNumObject(7).RT);
    }

    @Test
    void anEmptyPinIsMatchedToTheMgfOfItsRun() throws Exception {
        write("BEGIN IONS\nTITLE=run.7.7.2\nRTINSECONDS=120\nCHARGE=2+\n100.1 10\nEND IONS\n");
        Path pin = dir.resolve("run.pin");
        Files.write(pin, "SpecId\tLabel\tScanNr\tExpMass\tretentiontime\trank\tlog10_evalue\thyperscore\tPeptide\tProteins\n"
                .getBytes(StandardCharsets.UTF_8));
        PinMzmlMatcher matcher = new PinMzmlMatcher(dir.toString(), pin.toString());
        assertEquals(Set.of(7), matcher.mzmlReaders[0].getScanNums());
    }
}
