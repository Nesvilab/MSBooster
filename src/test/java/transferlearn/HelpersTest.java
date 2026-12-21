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

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import allconstants.Constants;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import peptideptmformatting.CustomMods;
import peptideptmformatting.PTMhandler;
import testutils.PtmTables;

// A predicted library names its proteins and genes as Philosopher names psm.tsv's, from the FASTA's
// full headers. FragCast's build-library writes the four columns itself. The AlphaPeptDeep server's
// library names a peptide's proteins by their second '|' field and names no gene, so it is named here
// instead, from the proteins of the files the server was sent (Helpers.loadNames).
public class HelpersTest {
    /** Two proteins with a gene, one without, one of an unknown three-field database, and a nuORF. */
    private static String fasta(Path dir) throws IOException {
        Path fasta = dir.resolve("db.fasta");
        Files.write(fasta, (">sp|P1|A_HUMAN Protein A OS=Homo sapiens OX=9606 GN=GENEA PE=1 SV=1\nPEPTIDEK\n" +
                ">sp|P2|B_HUMAN Protein B OS=Homo sapiens OX=9606 GN=GENEB PE=1 SV=1\nPEPTIDEK\n" +
                ">sp|P3|C_HUMAN Protein C OS=Homo sapiens OX=9606 PE=1 SV=1\nPEPTIDEK\n" +
                ">xx|P4|D_HUMAN Protein D OS=Homo sapiens OX=9606 GN=GENED PE=1 SV=1\nPEPTIDEK\n" +
                ">nuORF_7 chr1:100-200 uORF\nPEPTIDEK\n").getBytes(StandardCharsets.UTF_8));
        return fasta.toString();
    }

    /** A Parquet file written from {@code select}. */
    private static File parquet(Path dir, String name, String select) throws Exception {
        File parquet = dir.resolve(name).toFile();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (" + select + ") TO '" + parquet.getAbsolutePath().replace("\\", "/") +
                    "' (FORMAT PARQUET)");
        }
        return parquet;
    }

    /** Pairs as {@code VALUES} rows, each with its position: ('a', 'b', 0), ('c', 'd', 1). */
    private static String values(String... pairs) {
        List<String> rows = new ArrayList<>();
        for (int i = 0; i < pairs.length; i += 2) {
            rows.add("('" + pairs[i] + "', '" + pairs[i + 1] + "', " + i / 2 + ")");
        }
        return String.join(", ", rows);
    }

    /** A file the server is sent, as far as naming reads it: each peptide's sequence and proteins. */
    private static File serverInput(Path dir, String name, String... sequenceThenProteins) throws Exception {
        return parquet(dir, name, "SELECT sequence, proteins FROM (VALUES " + values(sequenceThenProteins) +
                ") t(sequence, proteins, i) ORDER BY i");
    }

    /** What {@link Helpers#loadNames} names each sequence of one input: its four protein columns. */
    private static Map<String, List<String>> namesOf(Path dir, String fasta, String... sequenceThenProteins)
            throws Exception {
        Map<String, List<String>> out = new HashMap<>();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.loadNames(conn, new File[]{serverInput(dir, "input.parquet", sequenceThenProteins)}, fasta);
            try (Statement stmt = conn.createStatement();
                 ResultSet rs = stmt.executeQuery("SELECT * FROM " + Helpers.NAMES)) {
                while (rs.next()) {
                    out.put(rs.getString(1), Arrays.asList(rs.getString(2), rs.getString(3), rs.getString(4),
                            rs.getString(5)));
                }
            }
        }
        return out;
    }

    // A shared peptide is named by its leading protein, and its genes are every protein's.
    @Test
    public void aSharedPeptideIsNamedByItsLeadingProteinAndEveryGene(@TempDir Path dir) throws Exception {
        assertEquals(Arrays.asList("P1", "GENEA", GROUP, "GENEA;GENEB"),
                namesOf(dir, fasta(dir), "PEPTIDEK", GROUP).get("PEPTIDEK"));
    }

    // MSFragger's pin ends every protein list with a ';', which is not a second protein.
    @Test
    public void aPinsTerminatedProteinListIsOneProtein(@TempDir Path dir) throws Exception {
        assertEquals(Arrays.asList("P1", "GENEA", "sp|P1|A_HUMAN", "GENEA"),
                namesOf(dir, fasta(dir), "PEPTIDEK", "sp|P1|A_HUMAN;").get("PEPTIDEK"));
    }

    // Every protein has a gene: its own, else its Protein ID, else - a header Philosopher reads no
    // Protein ID from but the whole header - its first word.
    @Test
    public void aProteinWithNoGeneIsNamedByItsProteinId(@TempDir Path dir) throws Exception {
        Map<String, List<String>> names = namesOf(dir, fasta(dir),
                "PEPTIDEK", "sp|P3|C_HUMAN", "SAMPLERK", "nuORF_7");
        assertEquals(Arrays.asList("P3", "P3", "sp|P3|C_HUMAN", "P3"), names.get("PEPTIDEK"));
        assertEquals(Arrays.asList("nuORF_7 chr1:100-200 uORF", "nuORF_7", "nuORF_7", "nuORF_7"),
                names.get("SAMPLERK"));
    }

    // Any x|x|x first word is read as UniProt's, whatever its database token.
    @Test
    public void everyThreeFieldHeaderIsReadAsUniProts(@TempDir Path dir) throws Exception {
        assertEquals(Arrays.asList("P4", "GENED", "xx|P4|D_HUMAN", "GENED"),
                namesOf(dir, fasta(dir), "PEPTIDEK", "xx|P4|D_HUMAN").get("PEPTIDEK"));
    }

    // A decoy the FASTA lacks is named from its target's header, and its names carry its prefix.
    @Test
    public void aDecoyIsNamedFromItsTargetWithItsPrefix(@TempDir Path dir) throws Exception {
        assertEquals(Arrays.asList("rev_P1", "rev_GENEA", "rev_sp|P1|A_HUMAN;sp|P2|B_HUMAN", "rev_GENEA;GENEB"),
                namesOf(dir, fasta(dir), "PEPTIDEK", "rev_sp|P1|A_HUMAN;sp|P2|B_HUMAN").get("PEPTIDEK"));
    }

    // Without a FASTA, a label is all there is to name a protein from, and it holds no gene.
    @Test
    public void withoutAFastaEachProteinIsNamedFromItsLabel(@TempDir Path dir) throws Exception {
        assertEquals(Arrays.asList("P1", "P1", GROUP, "P1;P2"),
                namesOf(dir, "", "PEPTIDEK", GROUP).get("PEPTIDEK"));
    }

    // The server is sent its peptides in files of 500000, and a library's chunk may hold any of them.
    @Test
    public void thePeptidesOfEveryFileTheServerWasSentAreNamed(@TempDir Path dir) throws Exception {
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.loadNames(conn, new File[]{serverInput(dir, "0.parquet", "PEPTIDEK", "sp|P1|A_HUMAN"),
                    serverInput(dir, "1.parquet", "SAMPLERK", "sp|P2|B_HUMAN")}, fasta(dir));
            try (Statement stmt = conn.createStatement();
                 ResultSet rs = stmt.executeQuery("SELECT string_agg(GeneName, ',' ORDER BY sequence) FROM " +
                         Helpers.NAMES)) {
                rs.next();
                assertEquals("GENEA,GENEB", rs.getString(1));
            }
        }
    }

    // --- the written library ------------------------------------------------------------------

    /** The 19 columns FragSpecLib writes, in its order - what a predicted library must line up with. */
    private static final String FRAGSPECLIB_HEADER = String.join("\t",
            "PrecursorMz", "ProductMz", "Annotation", "ProteinId", "GeneName", "PeptideSequence",
            "ModifiedPeptideSequence", "PrecursorCharge", "LibraryIntensity",
            "NormalizedRetentionTime", "PrecursorIonMobility", "FragmentType", "FragmentCharge",
            "FragmentSeriesNumber", "FragmentLossType", "AverageExperimentalRetentionTime",
            "AllMappedProteins", "AllMappedGenes", "Proteotypic");

    /** The proteins of the shared peptide most of these tests predict. */
    private static final String GROUP = "sp|P1|A_HUMAN;sp|P2|B_HUMAN";

    /** The columns every library row here shares: one y6 fragment of a doubly charged precursor. */
    private static final String FRAGMENT =
            "CAST(464.73 AS FLOAT) AS PrecursorMz, CAST(702.36 AS FLOAT) AS ProductMz, 'y6^1' AS Annotation, " +
            "CAST(2 AS SMALLINT) AS PrecursorCharge, CAST(10000 AS FLOAT) AS LibraryIntensity, " +
            "CAST(-17.75 AS FLOAT) AS NormalizedRetentionTime, CAST(0.7984 AS FLOAT) AS PrecursorIonMobility, " +
            "'y' AS FragmentType, CAST(1 AS SMALLINT) AS FragmentCharge, " +
            "CAST(6 AS SMALLINT) AS FragmentSeriesNumber, '' AS FragmentLossType, " +
            "CAST(0 AS SMALLINT) AS Proteotypic";

    /**
     * The server's library: its 15 columns, a row per peptide in the order given, each peptide's
     * proteins named as the server names them (P1;P2).
     */
    private static File serverLibrary(Path dir, String name, String... sequenceThenProteinId) throws Exception {
        return parquet(dir, name, "SELECT " + FRAGMENT + ", ProteinId, PeptideSequence, " +
                "PeptideSequence AS ModifiedPeptideSequence FROM (VALUES " + values(sequenceThenProteinId) +
                ") t(PeptideSequence, ProteinId, i) ORDER BY i");
    }

    /**
     * FragCast's library of PEPTIDEK, in GROUP: its 19 columns, the experimental retention time given
     * outright - the float column of nulls FragCast writes now, or the text {@code ''} it wrote before.
     */
    private static File fragCastLibrary(Path dir, String name, String averageExperimentalRt) throws Exception {
        return parquet(dir, name, "SELECT " + FRAGMENT + ", 'P1' AS ProteinId, 'GENEA' AS GeneName, " +
                "'PEPTIDEK' AS PeptideSequence, 'PEPTIDEK' AS ModifiedPeptideSequence, " + averageExperimentalRt +
                " AS AverageExperimentalRetentionTime, '" + GROUP + "' AS AllMappedProteins, " +
                "'GENEA;GENEB' AS AllMappedGenes");
    }

    private static File fragCastLibrary(Path dir) throws Exception {
        return fragCastLibrary(dir, "fragcast.parquet", "CAST(NULL AS FLOAT)");
    }

    /** A connection whose {@link Helpers#NAMES} names each sequence as its proteins in {@code fasta}. */
    private static Connection named(Path dir, String fasta, String... sequenceThenProteins) throws Exception {
        Connection conn = DriverManager.getConnection("jdbc:duckdb:");
        Helpers.loadNames(conn, new File[]{serverInput(dir, "input.parquet", sequenceThenProteins)}, fasta);
        return conn;
    }

    private static List<String[]> rows(Path tsv) throws IOException {
        List<String[]> rows = new ArrayList<>();
        for (String line : Files.readAllLines(tsv, StandardCharsets.UTF_8)) {
            rows.add(line.split("\t", -1));
        }
        return rows;
    }

    // The server's library comes out in the 19 columns of FragSpecLib's, named as FragCast names its
    // own: P1;P2 becomes the leading protein, its gene, the group, and every gene of it.
    @Test
    public void aServerLibraryIsNamedAsFragCastNamesItsOwn(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("library.tsv");
        try (Connection conn = named(dir, fasta(dir), "PEPTIDEK", GROUP)) {
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "server.parquet", "PEPTIDEK", "P1;P2")
                    .getAbsolutePath(), tsv.toString(), conn);
        }
        List<String[]> rows = rows(tsv);
        assertEquals(FRAGSPECLIB_HEADER, String.join("\t", rows.get(0)));
        String[] row = rows.get(1);
        assertEquals(19, row.length);
        assertEquals("P1", row[3]);
        assertEquals("GENEA", row[4]);
        assertEquals("\"\"", row[15], "a predicted library has no experimental retention time");
        assertEquals(GROUP, row[16]);
        assertEquals("GENEA;GENEB", row[17]);
        assertEquals("0", row[18]);
    }

    // The Parquet library is converted the same way, into the 19 typed columns FragCast writes.
    @Test
    public void aServerParquetIsNamedInTheLibrarySchema(@TempDir Path dir) throws Exception {
        File parquet = serverLibrary(dir, "server.parquet", "PEPTIDEK", "P1;P2");
        try (Connection conn = named(dir, fasta(dir), "PEPTIDEK", GROUP)) {
            FragCastPredictor.toLibrarySchema(parquet, new HashMap<>(), conn);
        }
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            try (Statement stmt = conn.createStatement()) {
                Map<String, String> columns = Helpers.columnTypes(stmt, parquet.getAbsolutePath());
                Map<String, String> expected = new LinkedHashMap<>();
                for (String[] column : Helpers.LIBRARY_SCHEMA) {
                    expected.put(column[0], column[1]);
                }
                assertEquals(expected, columns);
                try (ResultSet rs = stmt.executeQuery("SELECT ProteinId, GeneName, AllMappedProteins, " +
                        "AllMappedGenes FROM read_parquet('" + parquet.getAbsolutePath().replace("\\", "/") + "')")) {
                    rs.next();
                    assertEquals(Arrays.asList("P1", "GENEA", GROUP, "GENEA;GENEB"), Arrays.asList(
                            rs.getString(1), rs.getString(2), rs.getString(3), rs.getString(4)));
                }
            }
        }
    }

    // A library's fragments of one precursor are read in a row, so naming them - a join, which
    // keeps no order of its own - must leave every row where it was.
    @Test
    public void namingKeepsTheLibrarysRowOrder(@TempDir Path dir) throws Exception {
        String[] peptides = new String[400];
        String[] proteins = new String[400];
        for (int i = 0; i < 200; i++) {
            String sequence = "PEPTIDE" + Integer.toString(i * 7919 % 200, 26).toUpperCase() + "K";
            peptides[2 * i] = proteins[2 * i] = sequence;
            peptides[2 * i + 1] = "P" + i;
            proteins[2 * i + 1] = "sp|P" + i + "|X_HUMAN";
        }
        Path tsv = dir.resolve("library.tsv");
        try (Connection conn = named(dir, "", proteins)) {
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "server.parquet", peptides).getAbsolutePath(),
                    tsv.toString(), conn);
        }
        List<String[]> rows = rows(tsv);
        for (int i = 0; i < 200; i++) {
            assertEquals(peptides[2 * i], rows.get(i + 1)[5], "row " + i);
            assertEquals("sp|P" + i + "|X_HUMAN", rows.get(i + 1)[16], "row " + i);
        }
    }

    // A peptide the server predicted but no input named keeps the server's ProteinId in all four.
    @Test
    public void aPeptideNoInputNamedKeepsItsProteinId(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("library.tsv");
        try (Connection conn = named(dir, fasta(dir), "PEPTIDEK", GROUP)) {
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "server.parquet", "SAMPLERK", "P9")
                    .getAbsolutePath(), tsv.toString(), conn);
        }
        String[] row = rows(tsv).get(1);
        assertEquals(Arrays.asList("P9", "P9", "P9", "P9"), Arrays.asList(row[3], row[4], row[16], row[17]));
    }

    // FragCast names its library itself, and nothing here renames it - not even on a connection that
    // holds names for its peptides.
    @Test
    public void aFragCastLibraryKeepsTheNamesFragCastGaveIt(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("library.tsv");
        try (Connection conn = named(dir, fasta(dir), "PEPTIDEK", "sp|P3|C_HUMAN")) {
            Helpers.writeLibraryTsv(fragCastLibrary(dir).getAbsolutePath(), tsv.toString(), conn);
        }
        List<String[]> rows = rows(tsv);
        assertEquals(FRAGSPECLIB_HEADER, String.join("\t", rows.get(0)));
        String[] row = rows.get(1);
        assertEquals(Arrays.asList("P1", "GENEA", GROUP, "GENEA;GENEB"), Arrays.asList(row[3], row[4], row[16], row[17]));
    }

    // A library an older FragCast wrote in 17 columns (a real build-library output,
    // fragcast_lib_narrow.parquet) names no gene, and gets its Protein ID in each gene column - once
    // each, every row lined up with the 19-column header.
    @Test
    public void aLibraryAnOlderFragCastWroteConvertsStraightToTheTsv(@TempDir Path dir) throws Exception {
        File parquet = dir.resolve("narrow.parquet").toFile();
        Files.copy(new File("src/test/resources/fragcast_lib_narrow.parquet").toPath(), parquet.toPath());

        Path tsv = dir.resolve("narrow.tsv");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.writeLibraryTsv(parquet.getAbsolutePath(), tsv.toString(), conn);
        }
        List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);

        assertEquals(FRAGSPECLIB_HEADER, lines.get(0));
        assertEquals(268 + 1, lines.size(), "every row of the library, under one header");
        boolean sawGroup = false;
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(19, row.length, line);
            if (row[16].equals("sp|O75747|P3C2G_HUMAN;sp|Q7Z4L5|TT21B_HUMAN")) {
                sawGroup = true;
                assertEquals(Arrays.asList("O75747", "O75747", "O75747"), Arrays.asList(row[3], row[4], row[17]));
                assertEquals("0", row[18]);
            }
        }
        assertTrue(sawGroup, "the fixture's shared peptides went missing");
    }

    // FragCast now writes the experimental retention time as a float column of nulls where it wrote
    // the text '' before, and DuckDB puts the two in a TSV differently: '' as "", a null as nothing.
    // The library.tsv must not notice: byte for byte the file it always was, through either writer.
    @Test
    public void aNullRetentionTimeWritesTheTsvTheEmptyTextDid(@TempDir Path dir) throws Exception {
        File asText = fragCastLibrary(dir, "text.parquet", "''");
        File asNull = fragCastLibrary(dir, "null.parquet", "CAST(NULL AS FLOAT)");

        for (boolean appended : new boolean[] {false, true}) {
            byte[][] tsvs = new byte[2][];
            File[] libraries = {asText, asNull};
            for (int i = 0; i < 2; i++) {
                Path tsv = dir.resolve(libraries[i].getName() + appended + ".tsv");
                try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
                    if (appended) {
                        Helpers.convertParquetToLibraryTsv(libraries[i].getAbsolutePath(), tsv.toString(), conn);
                    } else {
                        Helpers.writeLibraryTsv(libraries[i].getAbsolutePath(), tsv.toString(), conn);
                    }
                }
                tsvs[i] = Files.readAllBytes(tsv);
            }
            assertTrue(Arrays.equals(tsvs[0], tsvs[1]), (appended ? "appended" : "written") + ":\n" +
                    new String(tsvs[0], StandardCharsets.UTF_8) + "\nbecame\n" + new String(tsvs[1], StandardCharsets.UTF_8));
            String row = new String(tsvs[1], StandardCharsets.UTF_8).split("\n")[1];
            assertEquals("\"\"", row.split("\t", -1)[15], "the cell the TSV has always held");
        }
    }
    // --- where each path writes -------------------------------------------------------------

    private static Set<String> names(Path dir) throws IOException {
        try (Stream<Path> files = Files.list(dir)) {
            return files.map(p -> p.getFileName().toString()).collect(Collectors.toSet());
        }
    }

    // The local FragCast path: one parquet becomes the library in one pass, under its own name.
    // No staging copy of a FASTA-scale library on the system drive, no second copy anywhere, and
    // one line ending throughout because one writer wrote every line. Nothing but the library is
    // left in the folder.
    @Test
    public void aFragCastLibraryIsWrittenInOnePassWithNothingLeftBeside(@TempDir Path dir) throws Exception {
        File parquet = fragCastLibrary(dir);
        Path tsv = dir.resolve("fresh.tsv");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.writeLibraryTsv(parquet.getAbsolutePath(), tsv.toString(), conn);
        }

        List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);
        assertEquals(FRAGSPECLIB_HEADER, lines.get(0));
        assertEquals(2, lines.size());
        assertEquals("GENEA", lines.get(1).split("\t", -1)[4]);
        assertFalse(new String(Files.readAllBytes(tsv), StandardCharsets.UTF_8).contains("\r"),
                "one writer, one line ending");
        assertEquals(new HashSet<>(Arrays.asList("fragcast.parquet", "fresh.tsv")), names(dir));
    }

    // The server path stages each chunk beside the library it joins - in its folder, never in
    // java.io.tmpdir, whose drive has nothing to do with the size of the library - under a fixed
    // name, so what a killed run leaves is overwritten next time rather than piling up.
    @Test
    public void aChunkIsStagedBesideItsLibrary(@TempDir Path dir) throws Exception {
        assertEquals(dir.toAbsolutePath().resolve("library.tsv" + Helpers.CHUNK),
                Helpers.chunkOf(dir.resolve("library.tsv")));
    }

    // The server client converts each downloaded chunk into the one library it is building: the
    // first chunk brings the header, the next joins under it, in the order the chunks came, and
    // no chunk's staging copy is left behind - not even what a killed run left under the chunk's
    // name, which only a chunk staged under that same name overwrites.
    @Test
    public void aSecondChunkIsAppendedUnderTheOneHeader(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("total.tsv");
        Files.write(Helpers.chunkOf(tsv), "half a chunk\n".getBytes(StandardCharsets.UTF_8));
        try (Connection conn = named(dir, fasta(dir), "PEPTIDEK", "sp|P1|A_HUMAN", "SAMPLERK", "sp|P2|B_HUMAN")) {
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "first.parquet", "PEPTIDEK", "P1")
                    .getAbsolutePath(), tsv.toString(), conn);
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "second.parquet", "SAMPLERK", "P2")
                    .getAbsolutePath(), tsv.toString(), conn);
        }

        List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);
        assertEquals(3, lines.size(), "one header, one row per chunk: " + lines);
        assertTrue(lines.get(0).startsWith("PrecursorMz\t"), lines.get(0));
        assertEquals("P1", lines.get(1).split("\t", -1)[3]);
        assertEquals("P2", lines.get(2).split("\t", -1)[3]);
        assertEquals("GENEB", lines.get(2).split("\t", -1)[4]);
        assertFalse(String.join("\n", lines).contains("half a chunk"), "the stale chunk was appended");
        assertEquals(new HashSet<>(Arrays.asList("db.fasta", "input.parquet", "first.parquet", "second.parquet",
                "total.tsv")), names(dir));
    }

    /**
     * A names table that exists but cannot be joined: its sequence is an INTEGER, which DuckDB
     * cannot compare PEPTIDEK with, so the COPY fails as a chunk is being staged.
     */
    private static Connection poisoned() throws Exception {
        Connection conn = DriverManager.getConnection("jdbc:duckdb:");
        try (Statement stmt = conn.createStatement()) {
            stmt.execute("CREATE TABLE " + Helpers.NAMES + " (sequence INTEGER, ProteinId VARCHAR, " +
                    "GeneName VARCHAR, AllMappedProteins VARCHAR, AllMappedGenes VARCHAR)");
            stmt.execute("INSERT INTO " + Helpers.NAMES + " VALUES (1, 'P2', 'GENEB', 'P2', 'GENEB')");
        }
        return conn;
    }

    // A chunk whose staging fails is removed - whatever was under its name, since a one-row COPY may
    // fail before it writes - and the library is left exactly as it was.
    @Test
    public void aChunkThatFailsMidwayIsRemovedAndTheLibraryLeftAsItWas(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("total.tsv");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.convertParquetToLibraryTsv(serverLibrary(dir, "first.parquet", "PEPTIDEK", "P1")
                    .getAbsolutePath(), tsv.toString(), conn);
        }
        byte[] before = Files.readAllBytes(tsv);

        File second = serverLibrary(dir, "second.parquet", "PEPTIDEK", "P2");
        Files.write(dir.resolve("total.tsv" + Helpers.CHUNK), "half a chunk\n".getBytes(StandardCharsets.UTF_8));
        try (Connection conn = poisoned()) {
            assertThrows(SQLException.class, () -> Helpers.convertParquetToLibraryTsv(
                    second.getAbsolutePath(), tsv.toString(), conn));
        }

        assertTrue(Arrays.equals(before, Files.readAllBytes(tsv)), "the library was touched");
        assertEquals(new HashSet<>(Arrays.asList("first.parquet", "second.parquet", "total.tsv")), names(dir));
    }

    // The server path's other scratch file, the CSV each peptide chunk is written as before DuckDB
    // turns it into a parquet, is named beside that parquet for the same reason.
    @Test
    public void aPeptideChunksCsvIsNamedBesideTheParquetItBecomes(@TempDir Path dir) throws Exception {
        assertEquals(dir.toAbsolutePath().resolve("spectraRT0.apd.csv"),
                Helpers.apdCsvOf(dir.resolve("spectraRT0").toString()));
    }

    // FragPipe's custom-modification string becomes the TSV MSBooster's modification tables read, and
    // they read only the name and the mass. A composition with an isotope (2H(6)) is copied as it
    // stands, a comma after the mass - the example of FragPipe's tooltip ends with one - is dropped
    // with the empty field it leaves, and an empty or blank entry is skipped rather than written as a
    // line with no mass column, which ended the run.
    @Test
    public void everyCustomModReadsBackWithItsMass() throws Exception {
        try (PtmTables tables = PtmTables.take()) {
            Helpers.customModsStringToTsv(" BiotinTagL@C,C(21)H(33)N(7)O(3)S(1),,463.23657;;" +
                    "BiotinTagH@C,C(21)H(27)2H(6)N(7)O(3)S(1),,469.27423; ;" +
                    "Glycan@N,C(88)H(146)N(2)O(70),,2026.68700;MyPTM@A,H(2)O(2)S(2),H(1)O(1),97.94962,");

            List<String> lines = Files.readAllLines(Paths.get(Constants.additionalModsFile));
            assertEquals(Arrays.asList("mod_name\tcomposition\tmodloss_composition\tmod_mass",
                    "BiotinTagL@C\tC(21)H(33)N(7)O(3)S(1)\t\t463.23657",
                    "BiotinTagH@C\tC(21)H(27)2H(6)N(7)O(3)S(1)\t\t469.27423",
                    "Glycan@N\tC(88)H(146)N(2)O(70)\t\t2026.68700",
                    "MyPTM@A\tH(2)O(2)S(2)\tH(1)O(1)\t97.94962"), lines);

            Map<String, Double> byResidue = PTMhandler.makeUnimodToModMassAll(true);
            assertEquals(463.23657, byResidue.get("CBiotinTagL"), 1e-9);
            assertEquals(469.27423, byResidue.get("CBiotinTagH"), 1e-9);
            assertEquals(2026.687, byResidue.get("NGlycan"), 1e-9);
            assertEquals(97.94962, byResidue.get("AMyPTM"), 1e-9);
            TreeMap<Double, HashSet<String>> byMass = PTMhandler.makeModAAmassToAlphapeptdeep();
            assertTrue(byMass.get(469.27423).contains("BiotinTagH"));
            assertTrue(byMass.get(97.94962).contains("MyPTM"));
        }
    }

    // An entry with several sites is written as one row per site, so the mod tables, which key a mod
    // by its one site, hold it on every residue it lists: before, @STY was keyed on S alone and the
    // mod was dropped from the peptides carrying it on T or Y, and @* on no residue at all. A terminus
    // is AlphaPeptDeep's Any_N-term, and a name may hold an '@' of its own.
    @Test
    public void aCustomModWithSeveralSitesIsKeyedOnEach() throws Exception {
        try (PtmTables tables = PtmTables.take()) {
            Helpers.customModsStringToTsv("SEE-CITE@STY,C(20)H(32)N(6)O(3)S(1),,436.22565;" +
                    "Any@*,H(2),,2.01565;Term@nK,C(1),,12.0;A@B@C,H(1),,1.00783");

            List<String> lines = Files.readAllLines(Paths.get(Constants.additionalModsFile));
            assertEquals(1 + 3 + 20 + 2 + 1, lines.size(), String.join("\n", lines));
            assertEquals("SEE-CITE@T\tC(20)H(32)N(6)O(3)S(1)\t\t436.22565", lines.get(2));

            Map<String, Double> byResidue = PTMhandler.makeUnimodToModMassAll(true);
            for (String site : new String[]{"S", "T", "Y"}) {
                assertEquals(436.22565, byResidue.get(site + "SEE-CITE"), 1e-9, site);
            }
            for (char site : CustomMods.WILDCARD_SITES.toCharArray()) {
                assertEquals(2.01565, byResidue.get(site + "Any"), 1e-9, String.valueOf(site));
            }
            assertEquals(12.0, byResidue.get("[Term"), 1e-9);
            assertEquals(12.0, byResidue.get("KTerm"), 1e-9);
            assertEquals(1.00783, byResidue.get("CA@B"), 1e-9);

            PTMhandler.makeModAAmassToAlphapeptdeep();
            assertEquals("Term@Any_N-term", PTMhandler.writeOutAlphapeptdeepModNames.get("Term@Any_N-term"));
            assertTrue(PTMhandler.alphapeptdeepModNames.contains("SEE-CITE@Y"));
            assertTrue(PTMhandler.alphapeptdeepModNames.contains("A@B@C"));
        }
    }
}
