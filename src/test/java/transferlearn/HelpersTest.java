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
import java.sql.SQLException;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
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

// The gene map answers two different lookups, and only one of them asks about a whole protein
// group: the librarytsv join matches ProteinId, which the server writes as the whole group and
// FragCast as the FIRST protein of the group. A map holding group keys alone misses FragCast's, and
// a gene name degrades to the accession it was meant to replace.
public class HelpersTest {
    /** A peptide list in the form both predictors' inputs take: a proteins column, one row each. */
    private static File peptideList(Path dir, String... proteins) throws Exception {
        StringBuilder sb = new StringBuilder("peptide,proteins,is_decoy\n");
        for (int i = 0; i < proteins.length; i++) {
            sb.append("PEPTIDE").append((char) ('A' + i)).append("K,").append(proteins[i]).append(",false\n");
        }
        File file = dir.resolve("peptides.csv").toFile();
        Files.write(file.toPath(), sb.toString().getBytes(StandardCharsets.UTF_8));
        return file;
    }

    private static HashMap<String, String> fasta(String... protGenePairs) {
        HashMap<String, String> protToGene = new HashMap<>();
        for (int i = 0; i < protGenePairs.length; i += 2) {
            protToGene.put(protGenePairs[i], protGenePairs[i + 1]);
        }
        return protToGene;
    }

    // The histone case from a real run: every peptide of the group is shared, so no row ever names
    // P1 on its own and the only key was P1;P2. FragCast's ProteinId is P1, which matched nothing.
    @Test
    public void everyProteinOfASharedGroupIsAKeyOfItsOwn(@TempDir Path dir) throws Exception {
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "sp|P1|A_HUMAN;sp|P2|B_HUMAN").getAbsolutePath(),
                fasta("P1", "GENEA", "P2", "GENEB"));

        assertEquals("GENEA", map.get("P1"), "FragCast names ProteinId after the first protein only");
        assertEquals("GENEB", map.get("P2"), "every protein of the group is a key, not only the first");
        assertEquals("GENEA;GENEB", map.get("P1;P2"), "the server writes the whole group as ProteinId");
    }

    // A peptide in one protein is the plain case and must keep answering as it always did.
    @Test
    public void aProteotypicPeptideStillMapsItsOneProtein(@TempDir Path dir) throws Exception {
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "sp|P1|A_HUMAN").getAbsolutePath(), fasta("P1", "GENEA"));

        assertEquals("GENEA", map.get("P1"));
        assertEquals(1, map.size(), "a single protein is not also a group: " + map);
    }

    // What a peptide states directly outranks what a group implies, whichever order they are read in.
    @Test
    public void aStandaloneProteinOutranksTheGroupsThatContainIt(@TempDir Path dir) throws Exception {
        for (String[] order : Arrays.asList(
                new String[] {"sp|P1|A_HUMAN", "sp|P1|A_HUMAN;sp|P2|B_HUMAN"},
                new String[] {"sp|P1|A_HUMAN;sp|P2|B_HUMAN", "sp|P1|A_HUMAN"})) {
            HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                    peptideList(dir, order).getAbsolutePath(), fasta("P1", "GENEA", "P2", "GENEB"));
            assertEquals("GENEA", map.get("P1"), "read in the order " + Arrays.toString(order));
        }
    }

    // A protein the FASTA does not name keeps answering with its accession, as it did before - the
    // point is that the lookup now finds an entry at all, not that it invents a gene.
    @Test
    public void aProteinMissingFromTheFastaAnswersWithItsAccession(@TempDir Path dir) throws Exception {
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "sp|P1|A_HUMAN;sp|P9|UNKNOWN_HUMAN").getAbsolutePath(),
                fasta("P1", "GENEA"));

        assertEquals("GENEA", map.get("P1"));
        assertEquals("P9", map.get("P9"));
    }

    // Both predictors label a decoy by prefixing the accession they read out of its header, so the
    // map has to be keyed that way or every decoy's gene degrades to the accession. A peptide sitting
    // in ONE decoy is the case a group's own handling never reaches.
    @Test
    public void aDecoyOnItsOwnIsKeyedAndNamedLikeOneInAGroup(@TempDir Path dir) throws Exception {
        HashMap<String, String> alone = Helpers.mapProteinsListToGenes(
                peptideList(dir, "rev_sp|P1|A_HUMAN").getAbsolutePath(), fasta("P1", "GENEA"));
        assertEquals("rev_GENEA", alone.get("rev_P1"));

        HashMap<String, String> grouped = Helpers.mapProteinsListToGenes(
                peptideList(dir, "rev_sp|P1|A_HUMAN;sp|P2|B_HUMAN").getAbsolutePath(),
                fasta("P1", "GENEA", "P2", "GENEB"));
        assertEquals(alone.get("rev_P1"), grouped.get("rev_P1"),
                "one protein and a group of one protein must answer the same way");
    }

    // A label with no database token is already its own accession, prefix and all. Putting the prefix
    // back on it gives rev_rev_P1 - a key nothing matches, which is the very failure the prefix
    // handling exists to prevent. FASTAs without pipes in their headers are the ones at risk.
    @Test
    public void aDecoyLabelWithNoDatabaseTokenIsNotPrefixedTwice(@TempDir Path dir) throws Exception {
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "rev_P1").getAbsolutePath(), fasta("P1", "GENEA"));

        assertEquals(new HashSet<>(Arrays.asList("rev_P1")), map.keySet());
        assertEquals("rev_P1", map.get("rev_P1"));
    }

    // A decoy the FASTA does not name answers with its prefixed accession, never with the target's.
    @Test
    public void aDecoyMissingFromTheFastaKeepsItsPrefix(@TempDir Path dir) throws Exception {
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "rev_sp|P9|UNKNOWN_HUMAN").getAbsolutePath(), fasta("P1", "GENEA"));
        assertEquals("rev_P9", map.get("rev_P9"));
    }

    // The list FragCast is given is a TSV whose protein column is full of pipes, and a short one
    // gives a delimiter sniffer more pipes than tabs to go on. Guessing '|' makes the whole run die
    // on "Referenced column proteins not found" - and only for small jobs, which is the worst
    // possible size to fail at. The extension already says what the delimiter is.
    @Test
    public void aShortPeptideListIsReadAtTheDelimiterItsNameImplies(@TempDir Path dir) throws Exception {
        File tsv = dir.resolve("peptides.tsv").toFile();
        Files.write(tsv.toPath(), ("peptide\tcharge\tproteins\n"
                + "PEPTIDEK\t2\trev_sp|P1|A_HUMAN\n"
                + "SAMPLERK\t2\tsp|P1|A_HUMAN\n"
                + "ANOTHERR\t2\trev_sp|P2|B_HUMAN;sp|P3|C_HUMAN\n").getBytes(StandardCharsets.UTF_8));

        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                tsv.getAbsolutePath(), fasta("P1", "GENEA"));

        assertEquals("GENEA", map.get("P1"));
    }

    // --- the written library.tsv --------------------------------------------------------------

    /** The 19 columns FragSpecLib writes, in its order - what a predicted library must line up with. */
    private static final String FRAGSPECLIB_HEADER = String.join("\t",
            "PrecursorMz", "ProductMz", "Annotation", "ProteinId", "GeneName", "PeptideSequence",
            "ModifiedPeptideSequence", "PrecursorCharge", "LibraryIntensity",
            "NormalizedRetentionTime", "PrecursorIonMobility", "FragmentType", "FragmentCharge",
            "FragmentSeriesNumber", "FragmentLossType", "AverageExperimentalRetentionTime",
            "AllMappedProteins", "AllMappedGenes", "Proteotypic");

    /**
     * One library row in the schema {@code FragCastPredictor.toLibrarySchema} leaves behind, or the
     * server's own when {@code group} is null - the difference being the two columns only FragCast
     * fills.
     */
    private static File library(Path dir, String proteinId, String group) throws Exception {
        return library(dir, group == null ? "server.parquet" : "fragcast.parquet", proteinId, group);
    }

    private static File library(Path dir, String name, String proteinId, String group) throws Exception {
        return library(dir, name, proteinId, group, "CAST(NULL AS FLOAT)");
    }

    /**
     * As above, with the experimental retention time a FragCast library holds given outright: the
     * float column of nulls FragCast writes now, or the text {@code ''} it wrote before.
     */
    private static File library(Path dir, String name, String proteinId, String group,
                                String averageExperimentalRt) throws Exception {
        File parquet = dir.resolve(name).toFile();
        String extra = group == null ? ""
                : averageExperimentalRt + " AS AverageExperimentalRetentionTime, '" + group + "' AS AllMappedProteins, ";
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (SELECT " +
                    "CAST(464.73 AS FLOAT) AS PrecursorMz, CAST(702.36 AS FLOAT) AS ProductMz, " +
                    "'y6^1' AS Annotation, '" + proteinId + "' AS ProteinId, " +
                    "'PEPTIDEK' AS PeptideSequence, 'PEPTIDEK' AS ModifiedPeptideSequence, " +
                    "CAST(2 AS SMALLINT) AS PrecursorCharge, CAST(10000 AS FLOAT) AS LibraryIntensity, " +
                    "CAST(-17.75 AS FLOAT) AS NormalizedRetentionTime, " +
                    "CAST(0.7984 AS FLOAT) AS PrecursorIonMobility, 'y' AS FragmentType, " +
                    "CAST(1 AS SMALLINT) AS FragmentCharge, CAST(6 AS SMALLINT) AS FragmentSeriesNumber, " +
                    "'' AS FragmentLossType, " + extra +
                    "CAST(0 AS SMALLINT) AS Proteotypic) TO '" +
                    parquet.getAbsolutePath().replace("\\", "/") + "' (FORMAT PARQUET)");
        }
        return parquet;
    }

    /** Each fixture through the path that produces it: FragCast's writer, or the server's appender. */
    private static String[] writeAndRead(Path dir, File parquet, HashMap<String, String> map,
                                         List<String> header) throws Exception {
        String tsv = dir.resolve(parquet.getName() + ".tsv").toString();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            if (parquet.getName().startsWith("server")) {
                Helpers.convertParquetToLibraryTsv(parquet.getAbsolutePath(), tsv, map, conn);
            } else {
                Helpers.writeLibraryTsv(parquet.getAbsolutePath(), tsv, map, conn);
            }
        }
        List<String> lines = Files.readAllLines(Paths.get(tsv), StandardCharsets.UTF_8);
        header.add(lines.get(0));
        return lines.get(1).split("\t", -1);
    }

    // A FragCast library must line up with the experimental one column for column, and both of its
    // gene columns must hold GENES: FragCast reads its own off the protein header, so it would write
    // the entry mnemonics A;B where the genes are GENEA;GENEB.
    @Test
    public void aFragCastLibraryKeepsItsGroupAndGetsRealGeneNames(@TempDir Path dir) throws Exception {
        String group = "sp|P1|A_HUMAN;sp|P2|B_HUMAN";
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, group).getAbsolutePath(), fasta("P1", "GENEA", "P2", "GENEB"));

        List<String> header = new ArrayList<>();
        String[] row = writeAndRead(dir, library(dir, "P1", group), map, header);

        assertEquals(FRAGSPECLIB_HEADER, header.get(0));
        assertEquals(19, row.length);
        assertEquals("P1", row[3], "ProteinId names the leading protein, as FragSpecLib's does");
        assertEquals("GENEA", row[4]);
        assertEquals(group, row[16], "the group is the only place a shared peptide's other proteins live");
        assertEquals("GENEA;GENEB", row[17]);
        assertEquals("0", row[18]);
    }

    // The same through a library FragCast itself wrote in the 17 columns (a real build-library output,
    // fragcast_lib_narrow.parquet), which reaches this converter without having been rewritten
    // first. It carries no gene columns of its own, so each gene column must appear exactly once -
    // a file that still had FragCast's two would come out with GeneName twice - and every row has to
    // line up with the 19-column header.
    @Test
    public void aLibraryFragCastWroteInTheSchemaConvertsStraightToTheTsv(@TempDir Path dir) throws Exception {
        File parquet = dir.resolve("narrow.parquet").toFile();
        Files.copy(new File("src/test/resources/fragcast_lib_narrow.parquet").toPath(), parquet.toPath());
        HashMap<String, String> map = Helpers.mapProteinsListToGenes(
                peptideList(dir, "sp|P12345|TEST_HUMAN", "sp|O75747|P3C2G_HUMAN;sp|Q7Z4L5|TT21B_HUMAN")
                        .getAbsolutePath(),
                fasta("P12345", "TESTGENE", "O75747", "PIK3C2G", "Q7Z4L5", "TTC21B"));

        String tsv = dir.resolve("narrow.tsv").toString();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.writeLibraryTsv(parquet.getAbsolutePath(), tsv, map, conn);
        }
        List<String> lines = Files.readAllLines(Paths.get(tsv), StandardCharsets.UTF_8);

        assertEquals(FRAGSPECLIB_HEADER, lines.get(0));
        assertEquals(268 + 1, lines.size(), "every row of the library, under one header");
        boolean sawGroup = false;
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(19, row.length, line);
            if (row[16].equals("sp|O75747|P3C2G_HUMAN;sp|Q7Z4L5|TT21B_HUMAN")) {
                sawGroup = true;
                assertEquals("O75747", row[3]);
                assertEquals("PIK3C2G", row[4]);
                //the gene, not the TT21B an entry name would give
                assertEquals("PIK3C2G;TTC21B", row[17]);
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
        String group = "sp|P1|A_HUMAN;sp|P2|B_HUMAN";
        HashMap<String, String> map = fasta("P1", "GENEA", "P2", "GENEB");
        File asText = library(dir, "text.parquet", "P1", group, "''");
        File asNull = library(dir, "null.parquet", "P1", group, "CAST(NULL AS FLOAT)");

        for (boolean appended : new boolean[] {false, true}) {
            byte[][] tsvs = new byte[2][];
            File[] libraries = {asText, asNull};
            for (int i = 0; i < 2; i++) {
                Path tsv = dir.resolve(libraries[i].getName() + appended + ".tsv");
                try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
                    if (appended) {
                        Helpers.convertParquetToLibraryTsv(libraries[i].getAbsolutePath(), tsv.toString(), map, conn);
                    } else {
                        Helpers.writeLibraryTsv(libraries[i].getAbsolutePath(), tsv.toString(), map, conn);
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

    // A protein group the map has no entry for still answers with accessions rather than mnemonics,
    // and never with the pipe-delimited headers.
    @Test
    public void anUnmappedGroupFallsBackToItsAccessions(@TempDir Path dir) throws Exception {
        List<String> header = new ArrayList<>();
        String[] row = writeAndRead(dir, library(dir, "P1", "sp|P1|A_HUMAN;sp|P2|B_HUMAN"),
                new HashMap<>(), header);

        assertEquals("P1;P2", row[17]);
        assertEquals("P1", row[4], "GeneName falls back the same way it always did");
    }

    // The server returns no group column, and none may be invented for it - its library keeps the 16
    // columns it has always had.
    @Test
    public void aServerLibraryGainsNoGroupColumns(@TempDir Path dir) throws Exception {
        List<String> header = new ArrayList<>();
        String[] row = writeAndRead(dir, library(dir, "P1", null), fasta("P1", "GENEA"), header);

        assertEquals(16, row.length);
        assertFalse(header.get(0).contains("AllMapped"), header.get(0));
        assertEquals("GENEA", row[4]);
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
        File parquet = library(dir, "P1", "sp|P1|A_HUMAN;sp|P2|B_HUMAN");
        Path tsv = dir.resolve("fresh.tsv");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.writeLibraryTsv(parquet.getAbsolutePath(), tsv.toString(),
                    fasta("P1", "GENEA", "P2", "GENEB"), conn);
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
        HashMap<String, String> map = fasta("P1", "GENEA", "P2", "GENEB");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.convertParquetToLibraryTsv(library(dir, "first.parquet", "P1", null).getAbsolutePath(),
                    tsv.toString(), map, conn);
            Helpers.convertParquetToLibraryTsv(library(dir, "second.parquet", "P2", null).getAbsolutePath(),
                    tsv.toString(), map, conn);
        }

        List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);
        assertEquals(3, lines.size(), "one header, one row per chunk: " + lines);
        assertTrue(lines.get(0).startsWith("PrecursorMz\t"), lines.get(0));
        assertEquals("P1", lines.get(1).split("\t", -1)[3]);
        assertEquals("P2", lines.get(2).split("\t", -1)[3]);
        assertEquals("GENEB", lines.get(2).split("\t", -1)[4]);
        assertFalse(String.join("\n", lines).contains("half a chunk"), "the stale chunk was appended");
        assertEquals(new HashSet<>(Arrays.asList("first.parquet", "second.parquet", "total.tsv")), names(dir));
    }

    /**
     * A gene map that binds but cannot be joined: the converter loads its map only into an empty
     * mapping table, so one already holding an INTEGER key makes DuckDB fail on the first ProteinId
     * it tries to cast - in the middle of the COPY, as a chunk is being staged.
     */
    private static Connection poisoned() throws Exception {
        Connection conn = DriverManager.getConnection("jdbc:duckdb:");
        try (Statement stmt = conn.createStatement()) {
            stmt.execute("CREATE TABLE mapping (key INTEGER, value VARCHAR)");
            stmt.execute("INSERT INTO mapping VALUES (1, 'GENEA')");
        }
        return conn;
    }

    // A chunk whose staging fails midway is removed - whatever was under its name, since a one-row
    // COPY may fail before it writes - and the library is left exactly as it was.
    @Test
    public void aChunkThatFailsMidwayIsRemovedAndTheLibraryLeftAsItWas(@TempDir Path dir) throws Exception {
        Path tsv = dir.resolve("total.tsv");
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Helpers.convertParquetToLibraryTsv(library(dir, "first.parquet", "P1", null).getAbsolutePath(),
                    tsv.toString(), fasta("P1", "GENEA"), conn);
        }
        byte[] before = Files.readAllBytes(tsv);

        File second = library(dir, "second.parquet", "P2", null);
        Files.write(dir.resolve("total.tsv" + Helpers.CHUNK), "half a chunk\n".getBytes(StandardCharsets.UTF_8));
        try (Connection conn = poisoned()) {
            assertThrows(SQLException.class, () -> Helpers.convertParquetToLibraryTsv(
                    second.getAbsolutePath(), tsv.toString(), fasta("P2", "GENEB"), conn));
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
