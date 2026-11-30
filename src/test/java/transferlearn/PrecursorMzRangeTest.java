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

package transferlearn;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import allconstants.NceConstants;

import java.io.File;
import java.nio.file.Path;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.ResultSet;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * {@code --min-precursor-mz} and {@code --max-precursor-mz}: how a range is read and checked, the m/z it
 * tests, and the prediction server's input, which MSBooster now expands into precursors itself so that
 * it can leave out those outside the range.
 */
public class PrecursorMzRangeTest {

    @TempDir
    Path tmp;

    // PEPTIDEK is 927.455 Da: m/z 928.46 at 1+, 464.73 at 2+, 310.16 at 3+ and 232.87 at 4+
    private static final double PEPTIDEK_2 = 464.734729;

    private static PrecursorMzRange range(String min, String max) {
        PrecursorMzRange range = new PrecursorMzRange();
        if (min != null) {
            range.accept(PrecursorMzRange.MIN_FLAG, min);
        }
        if (max != null) {
            range.accept(PrecursorMzRange.MAX_FLAG, max);
        }
        range.check(true);
        return range;
    }

    @Test
    public void theMzIsTheMonoisotopicPrecursorsAtItsCharge() {
        assertEquals(PEPTIDEK_2, PrecursorMzRange.precursorMz("PEPTIDEK", 2), 1e-4);
        assertEquals(928.462181, PrecursorMzRange.precursorMz("PEPTIDEK", 1), 1e-4);
        assertEquals(PrecursorMzRange.precursorMz("PEPTMIDEK", 2) + 15.9949 / 2,
                PrecursorMzRange.precursorMz("PEPTM[15.9949]IDEK", 2), 1e-9);
        assertEquals(PEPTIDEK_2 + 42.0106 / 2, PrecursorMzRange.precursorMz("[42.0106]PEPTIDEK", 2), 1e-4,
                "an N-terminal modification counts as any other");
    }

    @Test
    public void bothEndsAreInTheRange() {
        double mz = PrecursorMzRange.precursorMz("PEPTIDEK", 2);
        assertTrue(range(Double.toString(mz), null).admits("PEPTIDEK", 2));
        assertTrue(range(null, Double.toString(mz)).admits("PEPTIDEK", 2));
        assertFalse(range(Double.toString(Math.nextUp(mz)), null).admits("PEPTIDEK", 2));
        assertFalse(range(null, Double.toString(Math.nextDown(mz))).admits("PEPTIDEK", 2));
    }

    @Test
    public void withoutTheFlagsEveryPrecursorIsAdmitted() {
        PrecursorMzRange none = range(null, null);
        assertFalse(none.isSet());
        assertTrue(none.admits("PEPTIDEK", 6));
        assertTrue(none.builderArgs().isEmpty());
        assertFalse(none.leftNothing());
    }

    @Test
    public void theRangeCountsWhatItAdmitsAndWhatItLeavesOut() {
        PrecursorMzRange range = range("300", "1800");
        for (int z = 1; z <= 4; z++) {
            range.admits("PEPTIDEK", z);
        }
        assertEquals(3, range.admitted());
        assertEquals(1, range.outside());
        assertFalse(range.leftNothing());
        PrecursorMzRange high = range("1000", null);
        high.admits("PEPTIDEK", 2);
        assertTrue(high.leftNothing());
    }

    @Test
    public void aValueThatIsNoMzIsRefusedNamingItsFlag() {
        for (String bad : new String[]{"high", "-1", "NaN", "Infinity", ""}) {
            IllegalArgumentException e = assertThrows(IllegalArgumentException.class,
                    () -> new PrecursorMzRange().accept(PrecursorMzRange.MAX_FLAG, bad));
            assertTrue(e.getMessage().contains(PrecursorMzRange.MAX_FLAG), e.getMessage());
        }
    }

    @Test
    public void aMinimumNotBelowTheMaximumIsRefused() {
        for (String[] minMax : new String[][]{{"1800", "300"}, {"500", "500"}}) {
            PrecursorMzRange range = new PrecursorMzRange();
            range.accept(PrecursorMzRange.MIN_FLAG, minMax[0]);
            range.accept(PrecursorMzRange.MAX_FLAG, minMax[1]);
            IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> range.check(true));
            assertTrue(e.getMessage().contains("is not below"), e.getMessage());
        }
    }

    // A pin-derived run takes its precursors from the search, so a range there would be ignored
    @Test
    public void theRangeIsRefusedWithoutAPeptideList() {
        PrecursorMzRange range = new PrecursorMzRange();
        range.check(false);
        range.accept(PrecursorMzRange.MIN_FLAG, "300");
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> range.check(false));
        assertTrue(e.getMessage().contains("--peptide-list-to-predict"), e.getMessage());
    }

    @Test
    public void theLogNamesTheRange() {
        assertEquals("300-1800", range("300", "1800").describe());
        assertEquals("at least 300", range("300", null).describe());
        assertEquals("at most 1800", range(null, "1800").describe());
    }

    // --- the prediction server's input -------------------------------------------------------

    /** A peptide-list parquet as MSFragger writes one. */
    private File peptideList(String... peptides) throws Exception {
        File parquet = tmp.resolve("peptides.parquet").toFile();
        StringBuilder values = new StringBuilder();
        for (int i = 0; i < peptides.length; i++) {
            if (i > 0) {
                values.append(", ");
            }
            values.append("('").append(peptides[i]).append("', 'sp|P12345|PROT_HUMAN', false)");
        }
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (SELECT * FROM (VALUES " + values + ") AS t(peptide, proteins, is_decoy)) TO '" +
                    parquet.getAbsolutePath().replace("\\", "/") + "' (FORMAT PARQUET)");
        }
        return parquet;
    }

    /** The server's input for {@code peptides}, one peptide per file, as "sequence charge" per row. */
    private List<List<String>> apdInput(PrecursorMzRange range, int minCharge, int maxCharge, String... peptides)
            throws Exception {
        NceConstants.mzmlNCEs.put("HCD", String.valueOf(NceConstants.NCE));
        File[] files = Helpers.convertPeptideListToApdInput(peptideList(peptides).getAbsolutePath(),
                tmp.resolve("apd").toString(), 1, minCharge, maxCharge, range);
        List<List<String>> all = new ArrayList<>();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            for (File f : files) {
                List<String> rows = new ArrayList<>();
                try (ResultSet rs = stmt.executeQuery("SELECT sequence, CAST(charge AS VARCHAR) AS charge FROM read_parquet('" +
                        f.getAbsolutePath().replace("\\", "/") + "')")) {
                    while (rs.next()) {
                        rows.add(rs.getString("sequence") + " " + rs.getString("charge"));
                    }
                }
                all.add(rows);
            }
        }
        return all;
    }

    // The server expands charges only for an input whose first row names none, so a list mixing the two
    // was never expanded right; every precursor is named now, those outside the range left out.
    @Test
    public void theServerIsSentEveryPrecursorWithItsCharge() throws Exception {
        List<List<String>> files = apdInput(range("300", "1800"), 1, 4, "PEPTIDEK", "PEPTIDEK2");
        assertEquals(Arrays.asList(
                Arrays.asList("PEPTIDEK 1", "PEPTIDEK 2", "PEPTIDEK 3"),
                Collections.singletonList("PEPTIDEK 2")), files);
    }

    @Test
    public void withoutARangeEveryChargeOfTheRangeIsSent() throws Exception {
        List<List<String>> files = apdInput(range(null, null), 2, 3, "PEPTIDEK", "SEQUENCER4");
        assertEquals(Arrays.asList(
                Arrays.asList("PEPTIDEK 2", "PEPTIDEK 3"),
                Collections.singletonList("SEQUENCER 4")), files);
    }

    // The server cannot take an input with no rows, so a file the range empties is not written
    @Test
    public void aFileTheRangeEmptiesIsNotWritten() throws Exception {
        PrecursorMzRange range = range("400", "1800");
        List<List<String>> files = apdInput(range, 2, 3, "PEPTIDEK3", "PEPTIDEK");
        assertEquals(Collections.singletonList(Collections.singletonList("PEPTIDEK 2")), files);
        assertEquals(2, range.outside());
    }

    @Test
    public void aRangeThatEmptiesEveryFileWritesNone() throws Exception {
        PrecursorMzRange range = range("1000", null);
        assertTrue(apdInput(range, 2, 3, "PEPTIDEK").isEmpty());
        assertTrue(range.leftNothing());
    }
}
