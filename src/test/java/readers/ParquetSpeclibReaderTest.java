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
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.ScheduledThreadPoolExecutor;

import allconstants.Constants;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import peptideptmformatting.PeptideFormatter;
import predictions.PredictionEntry;
import predictions.PredictionEntryHashMap;
import readers.predictionreaders.LibraryTsvReader;
import readers.predictionreaders.ParquetSpeclibReader;

// Proves ParquetSpeclibReader produces the same predictions as LibraryTsvReader for the same
// FragCast build-library run (fragcast_lib.tsv and fragcast_lib.parquet hold identical content).
class ParquetSpeclibReaderTest {

    private static String res(String name) throws Exception {
        return Paths.get(Objects.requireNonNull(
                ParquetSpeclibReaderTest.class.getResource("/" + name)).toURI()).toString();
    }

    private static List<String> fragTuples(PredictionEntry pe) {
        float[] mz = pe.getMzs();
        float[] in = pe.getIntensities();
        int[] num = pe.getFragNums();
        int[] ch = pe.getCharges();
        String[] type = pe.getFragmentIonTypes();
        List<String> out = new ArrayList<>();
        for (int i = 0; i < mz.length; i++) {
            out.add(String.format("%s|%d|%d|%.4f|%.4f", type[i], num[i], ch[i], mz[i], in[i]));
        }
        Collections.sort(out);
        return out;
    }

    @Test
    void parquetMatchesTsv() throws Exception {
        parquetMatchesTsv("fragcast_lib");
    }

    // The library FragCast writes now: 17 columns, float32 m/z, intensities, RT and ion mobility,
    // int16 charges and series numbers. Rescoring reads this file directly, so every one of those
    // has to come through as the number the TSV of the same run holds.
    @Test
    void theNarrowParquetMatchesTsv() throws Exception {
        parquetMatchesTsv("fragcast_lib_narrow");
    }

    private static void parquetMatchesTsv(String fixture) throws Exception {
        Constants.unimodObo = res("unimod.obo");
        ScheduledThreadPoolExecutor es = new ScheduledThreadPoolExecutor(
                Math.max(1, Runtime.getRuntime().availableProcessors() - 1));

        PredictionEntryHashMap tsv =
                new LibraryTsvReader(res(fixture + ".tsv"), es, "unimod.obo").getPreds();
        PredictionEntryHashMap pq =
                new ParquetSpeclibReader(res(fixture + ".parquet"), es, new HashSet<>()).getPreds();

        assertFalse(tsv.isEmpty(), "TSV reader produced no predictions");
        assertEquals(tsv.keySet(), pq.keySet(), "precursor key sets differ");

        for (String key : tsv.keySet()) {
            PredictionEntry a = tsv.get(key);
            PredictionEntry b = pq.get(key);
            assertEquals(a.RT, b.RT, 1e-4f, "RT differs for " + key);
            assertEquals(a.IM, b.IM, 1e-4f, "IM differs for " + key);
            //a column that was not read comes back as 0, which a loose comparison could let through
            assertTrue(b.IM != 0f, "IM was not read for " + key);
            assertEquals(fragTuples(a), fragTuples(b), "fragments differ for " + key);
        }
        System.out.println("Parquet == TSV for " + tsv.keySet().size() + " precursors (" + fixture + ")");

        // allowedPrecursors filtering: restrict to a single precursor
        String one = tsv.keySet().iterator().next();
        HashSet<String> allowed = new HashSet<>();
        allowed.add(one);
        PredictionEntryHashMap filtered =
                new ParquetSpeclibReader(res(fixture + ".parquet"), es, allowed).getPreds();
        assertEquals(1, filtered.keySet().size(), "allowedPrecursors filter not applied");
        assertTrue(filtered.containsKey(one));
        es.shutdown();
    }

    // A library writes a terminal mod after an n or a c (the FragPipe notation) and a mass without a UniMod code
    // signed, as FragCast, FragSpecLib and the prediction server write it now; an older one wrote a '_' or a '.', or
    // nothing, and unsigned masses. Each is keyed as the pin's peptide is, so rescoring and the precursor filter find
    // the prediction whichever wrote it, from a library.parquet or a library.tsv.
    @Test
    void aTerminalModKeysAsThePinsPeptideWhateverItsMarker(@TempDir Path dir) throws Exception {
        Constants.unimodObo = res("unimod.obo");
        String[][] libraryAndPin = {
                {"n(UniMod:1)PEPTIDEK", "n[42.0106]PEPTIDEK"},
                {"PEPTIDERc(UniMod:2)", "PEPTIDERc[-0.9840]"},
                {"n(UniMod:1)SEQUENCEKc(UniMod:2)", "n[42.0106]SEQUENCEKc[-0.9840]"},
                {"PEPTIDEK(UniMod:121)c(UniMod:2)", "PEPTIDEK[114.0429]c[-0.9840]"},
                {"n(UniMod:1)M(UniMod:35)PEPTIDEK", "n[42.0106]M[15.9949]PEPTIDEK"},
                {"n[+42.0106]MASSK", "n[42.0106]MASSK"},
                {"MASSRc[-0.9840]", "MASSRc[-0.9840]"},
                {"n[+42.0106]SIGNEDKc[-0.9840]", "n[42.0106]SIGNEDKc[-0.9840]"},
                {"n[+123.4567]NOIDK", "n[123.4567]NOIDK"},
                {"NOIDRc[-12.3456]", "NOIDRc[-12.3456]"},
                {"MASSIVEK[+114.0429]", "MASSIVEK[114.0429]"},
                {"PEPM[+15.9949]TIDER", "PEPM[15.9949]TIDER"},
                {"PEPC[+280.1899]TIDER", "PEPC[280.1899]TIDER"},
                {"n[+42.010567]DECIMALSK", "n[42.0106]DECIMALSK"},
                {"n[+0.0000]NLLMASSK", "n[0.0000]NLLMASSK"},
                {"NLLMASSRc[+0.0000]", "NLLMASSRc[0.0000]"},
                //MSFragger's [-0.0000] is no mod: FragCast is sent the peptide without it, or writes it as +0.0000
                {"NEGATIVEK", "NEGAT[-0.0000]IVEK"},
                {"NEGAT[+0.0000]EDR", "NEGAT[-0.0000]EDR"},
                {"n[+0.0000]NEGNTERMK", "n[-0.0000]NEGNTERMK"},
                {"NEGCTERMRc[+0.0000]", "NEGCTERMRc[-0.0000]"},
                //an older FragCast copied the [-0.0000] it was sent
                {"STALET[-0.0000]IDEK", "STALET[-0.0000]IDEK"},
                {"STALENEGR[-0.0000]", "STALENEGRc[-0.0000]"},
                //an older library's '_' and '.'
                {"_(UniMod:1)UNDERK", "n[42.0106]UNDERK"},
                {"UNDERR_(UniMod:2)", "UNDERRc[-0.9840]"},
                {"_(UniMod:1)UNDERBOTHK_(UniMod:2)", "n[42.0106]UNDERBOTHKc[-0.9840]"},
                {"UNDERK(UniMod:121)_(UniMod:2)", "UNDERK[114.0429]c[-0.9840]"},
                {"_[+42.0106]UNDERMASSK", "n[42.0106]UNDERMASSK"},
                {"UNDERMASSR_[-0.9840]", "UNDERMASSRc[-0.9840]"},
                {"_[+0.0000]UNDERZEROK", "n[0.0000]UNDERZEROK"},
                {".(UniMod:1)ELVISK", "n[42.0106]ELVISK"},
                {"LIVESK.(UniMod:2)", "LIVESKc[-0.9840]"},
                {".[42.0106]DTMASSK", "n[42.0106]DTMASSK"},
                {"DTMASSR.[-0.984]", "DTMASSRc[-0.9840]"},
                //and a library that writes no marker
                {"(UniMod:1)ACETYLK", "n[42.0106]ACETYLK"},
                {"AMIDATEDK(UniMod:2)", "AMIDATEDKc[-0.9840]"},
                {"[42.0106]NAKEDMASSK", "n[42.0106]NAKEDMASSK"},
                {"PEPM(UniMod:35)TIDEK", "PEPM[15.9949]TIDEK"}};

        StringBuilder values = new StringBuilder();
        Set<String> pinKeys = new HashSet<>();
        for (String[] pair : libraryAndPin) {
            if (values.length() > 0) {
                values.append(", ");
            }
            values.append("('").append(pair[0]).append("')");
            pinKeys.add(new PeptideFormatter("K." + pair[1] + ".R", 2, "pin").getBaseCharge());
        }
        assertEquals(libraryAndPin.length, pinKeys.size(), "two rows name the same precursor");
        Path parquet = dir.resolve("terminal.parquet");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (SELECT seq AS ModifiedPeptideSequence, CAST(2 AS SMALLINT) AS PrecursorCharge, " +
                    "CAST(500.25 AS FLOAT) AS ProductMz, CAST(10000 AS FLOAT) AS LibraryIntensity, " +
                    "CAST(12.5 AS FLOAT) AS NormalizedRetentionTime, CAST(0.85 AS FLOAT) AS PrecursorIonMobility, " +
                    "'y' AS FragmentType, CAST(1 AS SMALLINT) AS FragmentCharge, " +
                    "CAST(3 AS SMALLINT) AS FragmentSeriesNumber " +
                    "FROM (VALUES " + values + ") AS t(seq)) TO '" +
                    parquet.toAbsolutePath().toString().replace("\\", "/") + "' (FORMAT PARQUET)");
        }

        //the same rows as a library.tsv. batmass-io holds one mod per residue and none at the C-term, so
        //LibraryTsvReader cannot key the C-term mod of a modified last residue, with a marker or without, and
        //leaves those rows out (aTsvPeptideWithTwoModsInARowGetsNoPrediction)
        Set<String> stacked = Set.of("PEPTIDEK(UniMod:121)c(UniMod:2)", "UNDERK(UniMod:121)_(UniMod:2)");
        Path tsv = dir.resolve("terminal.tsv");
        List<String> lines = new ArrayList<>();
        lines.add(TSV_HEADER);
        Set<String> tsvPinKeys = new HashSet<>();
        for (String[] pair : libraryAndPin) {
            lines.add("464.73\t500.25\tP12345\t" + pair[0] + "\t2\t10000\t12.5\t0.85\ty\t1\t3\t");
            if (!stacked.contains(pair[0])) {
                tsvPinKeys.add(new PeptideFormatter("K." + pair[1] + ".R", 2, "pin").getBaseCharge());
            }
        }
        Files.write(tsv, lines);

        ScheduledThreadPoolExecutor es = new ScheduledThreadPoolExecutor(1);
        try {
            PredictionEntryHashMap all =
                    new ParquetSpeclibReader(parquet.toString(), es, new HashSet<>()).getPreds();
            assertEquals(pinKeys, all.keySet());

            //the precursor filter is made of the pins' keys, so it keeps every one of them
            PredictionEntryHashMap filtered =
                    new ParquetSpeclibReader(parquet.toString(), es, new HashSet<>(pinKeys)).getPreds();
            assertEquals(pinKeys, filtered.keySet());

            //batmass-io reads a C-term mod only right after the last residue, so the reader gives it a copy of the
            //library without the markers, and removes the copy once it is read
            PredictionEntryHashMap fromTsv = new LibraryTsvReader(tsv.toString(), es, "unimod.obo").getPreds();
            assertEquals(tsvPinKeys, fromTsv.keySet());
            assertFalse(Files.exists(dir.resolve("terminal_unmarked.tsv")));

            PredictionEntryHashMap filteredTsv =
                    new LibraryTsvReader(tsv.toString(), es, "unimod.obo", new HashSet<>(tsvPinKeys)).getPreds();
            assertEquals(tsvPinKeys, filteredTsv.keySet());
        } finally {
            es.shutdown();
        }
    }

    private static final String TSV_HEADER = "PrecursorMz\tProductMz\tProteinId\tModifiedPeptideSequence\t" +
            "PrecursorCharge\tLibraryIntensity\tNormalizedRetentionTime\tPrecursorIonMobility\tFragmentType\t" +
            "FragmentCharge\tFragmentSeriesNumber\tFragmentLossType";

    // batmass-io reads one mod per residue or terminus. Of PEPTIDEK[+114.0429]c[-0.9840] it keeps the K's mod and
    // drops the C-term one, which would key that precursor as PEPTIDEK[+114.0429] and could give its prediction to
    // that precursor's PSMs; of SEQK(UniMod:121)c(UniMod:2) it reads the letters of the second token as residues.
    // LibraryTsvReader leaves such a row out, whatever its markers, so the other precursor keeps its own prediction
    // and the row gets none. Which of two rows batmass-io keys alike would win depends on the rows, so each library
    // is read with its rows in both orders.
    @Test
    void aTsvPeptideWithTwoModsInARowGetsNoPrediction(@TempDir Path dir) throws Exception {
        Constants.unimodObo = res("unimod.obo");
        //library sequence, its RT, and the pin's peptide whose prediction it is, or null for a row left out
        String[][] marked = {
                {"PEPTIDEK[+114.0429]", "10", "PEPTIDEK[114.0429]"},
                {"PEPTIDEK[+114.0429]c[-0.9840]", "20", null},
                {"SEQK(UniMod:121)c(UniMod:2)", "21", null},
                {"SEQK(UniMod:121)", "11", "SEQK[114.0429]"},
                {"MIXEDK(UniMod:121)", "12", "MIXEDK[114.0429]"},
                {"MIXEDK(UniMod:121).[-0.984]", "22", null},
                {"LEGACYK(UniMod:121)", "15", "LEGACYK[114.0429]"},
                {"LEGACYK(UniMod:121)_(UniMod:2)", "25", null},
                {"n(UniMod:1)NTERMK", "13", "n[42.0106]NTERMK"}};
        //a library with no marker at all, where the C-term mod is written right after the last residue's
        String[][] bare = {
                {"BAREK[114.0429][-0.984]", "23", null},
                {"BAREK[114.0429]", "13", "BAREK[114.0429]"},
                {"PEPM[15.9949]TIDEK", "14", "PEPM[15.9949]TIDEK"},
                {"PEPM[+15.9949][+0.9840]TIDEK", "24", null}};

        ScheduledThreadPoolExecutor es = new ScheduledThreadPoolExecutor(1);
        try {
            for (String[][] library : new String[][][] {marked, bare}) {
                assertTsvGivesEachPinItsOwnPrediction(dir, es, library);
            }
        } finally {
            es.shutdown();
        }
    }

    // batmass-io reads the letters of a C-term mod after its c as residues, and of PEPTIDEKc[-12.3456] it keeps
    // PEPTIDEK alone, which another row names too. LibraryTsvReader gives it a copy without the c, so each row keys
    // as its pin's peptide. An n before an N-term mod batmass-io reads as it is, so a library whose only markers are
    // n's is read without a copy.
    @Test
    void aTsvCtermModAfterItsCKeysAsThePinsPeptide(@TempDir Path dir) throws Exception {
        Constants.unimodObo = res("unimod.obo");
        String[][] cterm = {
                {"PEPTIDEK", "10", "PEPTIDEK"},
                {"PEPTIDEKc[-12.3456]", "20", "PEPTIDEKc[-12.3456]"},
                {"PEPTIDER", "11", "PEPTIDER"},
                {"PEPTIDERc(UniMod:2)", "21", "PEPTIDERc[-0.9840]"},
                {"n(UniMod:1)PEPTIDERc(UniMod:2)", "22", "n[42.0106]PEPTIDERc[-0.9840]"},
                {"n[+123.4567]NOIDK", "23", "n[123.4567]NOIDK"}};
        String[][] nterm = {
                {"PEPTIDEK", "30", "PEPTIDEK"},
                {"n(UniMod:1)PEPTIDEK", "31", "n[42.0106]PEPTIDEK"},
                {"n(UniMod:1)M(UniMod:35)PEPTIDEK", "32", "n[42.0106]M[15.9949]PEPTIDEK"},
                {"n[+123.4567]NOIDK", "33", "n[123.4567]NOIDK"},
                {"_(UniMod:1)OLDERK", "34", "n[42.0106]OLDERK"}};
        //an older library's '_' and '.' before a C-term mod
        String[][] older = {
                {"OLDERR", "40", "OLDERR"},
                {"OLDERR_(UniMod:2)", "41", "OLDERRc[-0.9840]"},
                {"OLDERK", "42", "OLDERK"},
                {"OLDERK.[-0.984]", "43", "OLDERKc[-0.9840]"}};

        ScheduledThreadPoolExecutor es = new ScheduledThreadPoolExecutor(1);
        try {
            for (String[][] library : new String[][][] {cterm, nterm, older}) {
                assertTsvGivesEachPinItsOwnPrediction(dir, es, library);
            }
        } finally {
            es.shutdown();
        }
    }

    //writes the library rows (sequence, RT, and the pin's peptide whose prediction it is, or null for a row left
    //out) as a library.tsv, in both orders, and checks LibraryTsvReader keys each to its pin's peptide, with its RT,
    //and leaves no copy behind
    private static void assertTsvGivesEachPinItsOwnPrediction(Path dir, ScheduledThreadPoolExecutor es,
                                                              String[][] library) throws Exception {
        Map<String, Float> pinKeyToRt = new HashMap<>();
        for (String[] row : library) {
            if (row[2] != null) {
                pinKeyToRt.put(new PeptideFormatter("K." + row[2] + ".R", 2, "pin").getBaseCharge(),
                        Float.parseFloat(row[1]));
            }
        }
        for (boolean reversed : new boolean[] {false, true}) {
            Path tsv = dir.resolve("stacked.tsv");
            List<String> lines = new ArrayList<>();
            lines.add(TSV_HEADER);
            for (int i = 0; i < library.length; i++) {
                String[] row = library[reversed ? library.length - 1 - i : i];
                lines.add((400 + i) + ".25\t500.25\tP12345\t" + row[0] + "\t2\t10000\t" + row[1] +
                        "\t0.85\ty\t1\t3\t");
            }
            Files.write(tsv, lines);

            PredictionEntryHashMap preds =
                    new LibraryTsvReader(tsv.toString(), es, "unimod.obo").getPreds();
            assertEquals(pinKeyToRt.keySet(), preds.keySet());
            for (Map.Entry<String, Float> e : pinKeyToRt.entrySet()) {
                assertEquals(e.getValue(), preds.get(e.getKey()).RT, 1e-4f, e.getKey());
            }
            assertFalse(Files.exists(dir.resolve("stacked_unmarked.tsv")));
        }
    }
}
