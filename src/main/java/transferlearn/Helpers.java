package transferlearn;

import allconstants.Constants;
import allconstants.NceConstants;
import com.google.gson.Gson;
import com.google.gson.reflect.TypeToken;
import peptideptmformatting.CustomMods;
import peptideptmformatting.PeptideFormatter;
import utils.Multithreader;
import utils.Print;
import utils.ProgressReporter;
import utils.ProteinLabels;

import javax.net.ssl.HttpsURLConnection;
import java.io.*;
import java.lang.reflect.Type;
import java.net.HttpURLConnection;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.sql.*;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.stream.Collectors;

import static utils.Print.printInfo;

public class Helpers {
    /** The column naming a peptide's leading protein, which every library carries. */
    private static final String PROTEIN_ID = "ProteinId";

    /** The column naming a peptide's whole protein group; only FragCast returns one. */
    private static final String ALL_MAPPED_PROTEINS = "AllMappedProteins";

    /**
     * The experimental retention time FragSpecLib's library carries and a predicted one has none of;
     * only FragCast returns the column. It used to arrive as the text {@code ''} and now arrives as a
     * float column of nulls - and DuckDB writes the two differently to a library.tsv: an empty text
     * as {@code ""}, a null as nothing at all. The TSV keeps the {@code ""} it has always had.
     */
    private static final String AVERAGE_EXPERIMENTAL_RT = "AverageExperimentalRetentionTime";

    /**
     * That group reduced to the form the gene map is keyed in: {@code sp|P1|A_HUMAN;sp|P2|B_HUMAN}
     * becomes {@code P1;P2}.
     *
     * <p>This has to reproduce {@link #transformProteins} exactly, key for key, or the lookup misses
     * and the genes fall back to accessions. So it mirrors both of that method's rules: an accession
     * is the second pipe-delimited token when there is one and the label itself otherwise (which is
     * {@link #extractFromPipeSplit}), and a decoy keeps its prefix - MSFragger writes that prefix on
     * the {@code sp} token, so taking the accession alone would silently turn a decoy into its
     * target.
     *
     * <p>What it does not reproduce is the de-duplication {@link ProteinLabels#normalize} does, and it
     * does not have to: every writer normalises before a predictor ever sees the column, so a group
     * reaching a library cannot repeat a protein. A group that somehow did would miss this lookup and
     * fall back to its accessions, which is a duller answer rather than a wrong one.
     */
    private static String accessionsOfGroup() {
        final String prefix = Constants.decoyPrefix.replace("'", "''");
        return "array_to_string(list_transform(string_split(p." + ALL_MAPPED_PROTEINS + ", ';'), " +
                "x -> CASE WHEN len(string_split(x, '|')) >= 2 " +
                "THEN (CASE WHEN starts_with(x, '" + prefix + "') THEN '" + prefix + "' ELSE '' END) " +
                "|| string_split(x, '|')[2] " +
                "ELSE x END), ';')";
    }

    /**
     * A file's size in words, for a log line saying how much a step is about to read or has written.
     * The unit is chosen by what the number rounds to, so a size just under a boundary reads as
     * "1.00 GB" rather than "1000.0 MB".
     */
    static String fileSize(File file) {
        final double bytes = file.length();
        if (bytes >= 999.95e6) {
            return String.format(Locale.US, "%.2f GB", bytes / 1e9);
        }
        if (bytes >= 999.95e3) {
            return String.format(Locale.US, "%.1f MB", bytes / 1e6);
        }
        return String.format(Locale.US, "%.1f KB", bytes / 1e3);
    }

    static HttpURLConnection setUpConnection(String serverString, URL serverURL) throws IOException {
        //set up connection
        HttpURLConnection connection;
        if (serverString.startsWith("http:")) {
            connection = (HttpURLConnection) serverURL.openConnection();
        } else { //https:
            connection = (HttpsURLConnection) serverURL.openConnection();
        }
        return connection;
    }

    static HashMap<String, Object> readJsonResponse(InputStream stream) throws IOException {
        try (InputStreamReader reader = new InputStreamReader(stream, StandardCharsets.UTF_8)) {
            Gson gson = new Gson();

            // Use Object for values so nested objects are deserialized as Maps
            Type type = new TypeToken<HashMap<String, Object>>() {}.getType();

            return gson.fromJson(reader, type);
        }
    }

    static void convertCsvToParquet(String csvFilePath, String parquetFilePath, boolean deleteCsv) {
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:")) {
            Statement stmt = conn.createStatement();

            // More control over CSV reading and Parquet writing
            String sql = String.format(
                    "COPY (SELECT * FROM read_csv('%s', " +
                            "  header=true, " +
                            "  auto_detect=true, " +
                            "  sample_size=1000" +
                            ")) TO '%s' (FORMAT PARQUET, " +
                            "  COMPRESSION 'SNAPPY', " +
                            "  ROW_GROUP_SIZE 100000" +
                            ")",
                    sqlPath(csvFilePath), sqlPath(parquetFilePath)
            );

            stmt.execute(sql);
            Print.printInfo(csvFilePath + " successfully converted to parquet");
            if (deleteCsv) {
                Print.printInfo("Now deleting " + csvFilePath);
                File csvFile = new File(csvFilePath);
                csvFile.delete();
            }

        } catch (SQLException e) {
            Print.printError("Error converting " + csvFilePath + " to parquet: " + e.getMessage());
            e.printStackTrace();
            throw new RuntimeException(e);
        }
    }

    /**
     * Writes the rows of {@code sources}, in order, as the one Parquet file {@code target}, with
     * {@code footer} as its key-value metadata in {@code footer}'s order - the server path's merge of
     * the chunks it downloaded.
     */
    static void mergeParquet(List<String> sources, File target, Map<String, String> footer)
            throws SQLException {
        final String fileList = sources.stream()
                .map(p -> "'" + sqlPath(p) + "'")
                .collect(Collectors.joining(", "));
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (SELECT * FROM read_parquet([" + fileList + "])) TO '" +
                    sqlPath(target.getAbsolutePath()) + "' (FORMAT PARQUET" +
                    MetaFile.kvMetadataOption(footer) + ")");
        }
    }

    /**
     * Gives the Parquet file {@code parquet} {@code footer} as its key-value metadata, in
     * {@code footer}'s order - what the server path does to a library the server wrote, which carries
     * none of the meta file's pairs of its own. A Parquet footer cannot be edited where it is, so the
     * library is copied whole, with the footer, to a file staged beside it, and that file is then
     * moved over it with {@link #replaceFile}. The library is never deleted to make room: a copy that
     * fails leaves it as it was and removes what was staged, and a move that fails leaves it as it
     * was with the staged copy beside it, which the error names. Whatever key-value metadata the
     * library had is replaced. Nothing is done when the footer is empty: a library that records
     * nothing is left exactly as it was downloaded.
     *
     * @throws SQLException when the copy fails
     * @throws IOException  when the copy cannot be moved over the library
     */
    static void writeFooter(File parquet, Map<String, String> footer) throws SQLException, IOException {
        if (footer.isEmpty()) {
            return;
        }
        final File staged = new File(parquet.getAbsolutePath() + ".footer.parquet");
        //a whole pass over the library, so said out loud and by file name
        Print.printInfo("Recording the " + MetaFile.FLAG + " pairs in the library's Parquet footer: " +
                "rewriting " + parquet.getAbsolutePath() + " (" + fileSize(parquet) + ")");
        final long startTime = System.nanoTime();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            stmt.execute("COPY (SELECT * FROM read_parquet('" + sqlPath(parquet.getAbsolutePath()) +
                    "')) TO '" + sqlPath(staged.getAbsolutePath()) + "' (FORMAT PARQUET" +
                    MetaFile.kvMetadataOption(footer) + ")");
        } catch (SQLException e) {
            staged.delete();
            throw e;
        }
        try {
            replaceFile(staged, parquet);
        } catch (IOException e) {
            throw new IOException("Could not replace " + parquet + " with " + staged +
                    ", the same library with its footer", e);
        }
        Print.printInfo("Rewriting " + parquet.getAbsolutePath() + " took " +
                (System.nanoTime() - startTime) / 1000000 + " milliseconds");
    }

    /**
     * Moves {@code staged} over {@code target}, replacing it: a library rewritten beside itself put
     * in its own place.
     *
     * <p>The move is atomic, so {@code target} is never deleted before its replacement is in place:
     * at every moment it is one whole file, the original until the move and the replacement after
     * it, and a move that fails leaves the original where it was and {@code staged} beside it.
     *
     * <p>Only when the file system refuses an atomic move does this fall back to an ordinary replacing
     * move, and that one is weaker: the JDK carries it out by deleting {@code target} first, so a
     * failure part-way can leave {@code staged} as the only copy. The JDK refuses an atomic move only
     * between file stores, and a file staged in its target's own directory is on the same one, so
     * the fallback is there for a file system that departs from that, not for the files written here.
     */
    static void replaceFile(File staged, File target) throws IOException {
        try {
            Files.move(staged.toPath(), target.toPath(),
                    StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
        } catch (AtomicMoveNotSupportedException e) {
            Files.move(staged.toPath(), target.toPath(), StandardCopyOption.REPLACE_EXISTING);
        }
    }

    /** A path as a DuckDB string literal's content: forward slashes, single quotes doubled. */
    private static String sqlPath(String path) {
        return path.replace("\\", "/").replace("'", "''");
    }

    /** What a chunk joining a library is staged under, beside it: appended, then removed. */
    static final String CHUNK = ".chunk";

    /** A library with no rows yet: not there, or there and empty. */
    private static boolean isFresh(Path library) throws IOException {
        return !Files.exists(library) || Files.size(library) == 0;
    }

    /**
     * Where a chunk of {@code library} is staged: in the library's own folder, on the drive that is
     * holding the library anyway - never {@code java.io.tmpdir}, whose drive has nothing to do with
     * how large a library is. A fixed name, so what a killed run leaves is overwritten next time.
     */
    static Path chunkOf(Path library) {
        final Path whole = library.toAbsolutePath();
        return whole.resolveSibling(whole.getFileName() + CHUNK);
    }

    /**
     * The CSV a peptide chunk is written as on its way to {@code <parquetBasename>.parquet}: beside
     * that parquet, never in {@code java.io.tmpdir}, and under a fixed name for the same reason.
     */
    static Path apdCsvOf(String parquetBasename) {
        return Paths.get(parquetBasename + ".apd.csv").toAbsolutePath();
    }

    /**
     * Writes {@code parquet} as the library {@code tsv} - the local FragCast path.
     *
     * <p>FragCast predicts the whole library into one parquet, so this is one COPY, header and all,
     * straight into the library: no staging file anywhere, no second copy of a FASTA-scale library,
     * one pass where the server path's staging takes two. What a failed run leaves under the
     * library's name is of no use, and the next run clears it like any other stale output.
     */
    static void writeLibraryTsv(String parquet, String tsv, HashMap<String, String> protToGene,
                                Connection conn) throws SQLException, IOException {
        try (Statement stmt = conn.createStatement()) {
            loadMapping(conn, stmt, protToGene);
            final Path library = Paths.get(tsv).toAbsolutePath();
            final File parquetFile = new File(parquet);
            //Said out loud and by file name: on a FASTA-scale library it is minutes with nothing
            //else printed.
            Print.printInfo("Converting parquet to library.tsv format: reading " +
                    parquetFile.getAbsolutePath() + " (" + fileSize(parquetFile) + ") and writing " + library);
            final long startTime = System.nanoTime();
            stmt.execute(libraryCopy(stmt, parquet, library, true));
            Print.printInfo("Writing " + library + " (" + fileSize(library.toFile()) + ") took " +
                    (System.nanoTime() - startTime) / 1000000 + " milliseconds");
        }
    }

    /**
     * Appends {@code parquet} to the library {@code tsv} - the server path.
     *
     * <p>The server predicts one job of 500000 peptides at a time, and each downloaded chunk joins
     * the one library as it arrives. COPY cannot append, so the chunk is staged first - beside the
     * library (see {@link #chunkOf}), never in {@code java.io.tmpdir} - then appended and removed.
     * The first chunk's staging carries the header; the later ones join under it.
     */
    static void convertParquetToLibraryTsv(String parquet, String tsv, HashMap<String, String> protToGene,
                                           Connection conn) throws SQLException, IOException {
        try (Statement stmt = conn.createStatement()) {
            loadMapping(conn, stmt, protToGene);
            final Path library = Paths.get(tsv).toAbsolutePath();
            final Path chunk = chunkOf(library);
            final File parquetFile = new File(parquet);
            //Two passes, each said out loud and by file name: the chunk is written, then appended.
            Print.printInfo("Converting parquet to library.tsv format: reading " +
                    parquetFile.getAbsolutePath() + " (" + fileSize(parquetFile) + ") and writing chunk " +
                    chunk + " to append to " + library);
            final long startTime = System.nanoTime();
            try {
                stmt.execute(libraryCopy(stmt, parquet, chunk, isFresh(library)));
                Print.printInfo("Writing chunk " + chunk + " (" + fileSize(chunk.toFile()) + ") took " +
                        (System.nanoTime() - startTime) / 1000000 + " milliseconds; appending it to " + library);
                final long appendStart = System.nanoTime();
                try (OutputStream out = Files.newOutputStream(library,
                        StandardOpenOption.APPEND, StandardOpenOption.CREATE)) {
                    Files.copy(chunk, out);
                }
                Print.printInfo("Appending to " + library + " took " +
                        (System.nanoTime() - appendStart) / 1000000 + " milliseconds, file is now " +
                        fileSize(library.toFile()));
            } finally {
                Files.deleteIfExists(chunk);
            }
        }
    }

    /** Loads the protein-to-gene map into the connection's mapping table, once per connection. */
    private static void loadMapping(Connection conn, Statement stmt, HashMap<String, String> protToGene)
            throws SQLException {
        stmt.execute("CREATE TABLE IF NOT EXISTS mapping (key VARCHAR, value VARCHAR)");

        try (ResultSet check = stmt.executeQuery("SELECT COUNT(*) FROM mapping")) {
            check.next();
            if (check.getLong(1) == 0) {
                Print.printInfo("Loading fasta to sql");
                conn.setAutoCommit(false);
                try (PreparedStatement pstmt = conn.prepareStatement("INSERT INTO mapping VALUES (?, ?)")) {
                    int count = 0;
                    for (Map.Entry<String, String> entry : protToGene.entrySet()) {
                        pstmt.setString(1, entry.getKey());
                        pstmt.setString(2, entry.getValue());
                        pstmt.addBatch();
                        if (++count % 10000 == 0) pstmt.executeBatch();
                    }
                    pstmt.executeBatch();
                }
                conn.commit();
                conn.setAutoCommit(true);
                stmt.execute("CREATE INDEX IF NOT EXISTS mapping_idx ON mapping(key)");
            }
        }
    }

    /**
     * The COPY that writes {@code parquet}'s rows to {@code target} as library.tsv rows, each gene
     * column looked up from the mapping table. The header, when asked for, is the select list's own
     * names, so it cannot fall out of step with the columns. USE_TMP_FILE false: DuckDB otherwise
     * writes a tmp_<name> sibling and renames it whenever the target already exists, as a stale
     * chunk does.
     */
    private static String libraryCopy(Statement stmt, String parquet, Path target, boolean header)
            throws SQLException {
        // Fetch column names from parquet
        try (ResultSet rs = stmt.executeQuery(
                String.format("SELECT * FROM read_parquet('%s') LIMIT 1", parquet.replace("'", "''")))) {

            ResultSetMetaData meta = rs.getMetaData();
            int colCount = meta.getColumnCount();

            //Only FragCast returns a protein group; the server has no such column, and then there
            //is no group to name genes for. Whether this library has one falls out of building
            //the select, so it is not looked for twice.
            final String groupKey = accessionsOfGroup();
            boolean hasGroup = false;

            //Each gene column follows the protein column it names, and is derived here rather than
            //kept from the predictor: a predictor reads its gene off the protein header, which
            //gives the entry mnemonic and not the gene. Both come from the FASTA instead.
            StringBuilder select = new StringBuilder();
            for (int i = 1; i <= colCount; i++) {
                String col = meta.getColumnName(i);
                if (AVERAGE_EXPERIMENTAL_RT.equals(col)) {
                    select.append("COALESCE(CAST(p.").append(col).append(" AS VARCHAR), '') AS ").append(col);
                } else {
                    select.append("p.").append(col);
                }
                if (PROTEIN_ID.equals(col)) {
                    select.append(", COALESCE(m.value, p.").append(PROTEIN_ID).append(") AS GeneName");
                } else if (ALL_MAPPED_PROTEINS.equals(col)) {
                    hasGroup = true;
                    select.append(", COALESCE(g.value, ").append(groupKey).append(") AS AllMappedGenes");
                }
                if (i != colCount) select.append(", ");
            }

            //The group's genes are looked up under the group's own key, which the map holds
            //alongside the per-protein ones - the accessions in the order the predictor was
            //given them, which is the order it wrote AllMappedProteins in.
            String groupJoin = hasGroup ? " LEFT JOIN mapping g ON g.key = " + groupKey : "";
            return String.format(
                    "COPY (" +
                            "SELECT %s " +
                            "FROM read_parquet('%s') p " +
                            "LEFT JOIN mapping m ON p.ProteinId = m.key%s" +
                            ") TO '%s' (FORMAT CSV, DELIMITER '\t', HEADER %s, USE_TMP_FILE false);",
                    select,
                    parquet.replace("'", "''"),
                    groupJoin,
                    target.toString().replace("\\", "/").replace("'", "''"),
                    header
            );
        }
    }

    /**
     * The peptide list as the prediction server's input, in files of at most {@code maxSize} peptides
     * each. Every precursor is named with its charge, so the server expands nothing: a peptide that
     * names a charge keeps it, and one that does not is written once per charge in
     * {@code minCharge..maxCharge}. A precursor outside {@code mzRange} is left out, and a file left
     * with no precursor is not written, since the server cannot take an empty one.
     */
    static File[] convertPeptideListToApdInput(String inputParquet, String outputParquetBasename, int maxSize,
                                               int minCharge, int maxCharge, PrecursorMzRange mzRange) {
        final List<File> inputFiles = new ArrayList<>();
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {
            // Get number of lines for progress reporting and splitting into smaller files
            ResultSet rs = stmt.executeQuery("SELECT COUNT(*) FROM read_parquet('" + inputParquet + "')");
            rs.next();
            int lines = rs.getInt(1);
            ProgressReporter pr = new ProgressReporter(lines);
            Print.printInfo(lines + " peptides to convert");

            //split into even groups of max size maxSize
            Multithreader mt = new Multithreader(lines, (int) Math.ceil((double) lines / (double) maxSize));

            // Query input parquet
            rs = stmt.executeQuery("SELECT peptide, proteins, is_decoy FROM read_parquet('" + inputParquet + "')");

            //send to mini method
            printInfo("Converting peptide list to AlphaPeptDeep parquet");
            for (int i = 0; i < mt.indices.length - 1; i++) {
                File inputFile = convertPeptideListToApdInput(rs, outputParquetBasename + i,
                        pr, mt.indices[i + 1] - mt.indices[i], minCharge, maxCharge, mzRange);
                if (inputFile != null) {
                    inputFiles.add(inputFile);
                }
            }
        } catch (SQLException e) {
            throw new RuntimeException(e);
        }
        mzRange.report();
        return inputFiles.toArray(new File[0]);
    }

    /**
     * One file of {@link #convertPeptideListToApdInput(String, String, int, int, int, PrecursorMzRange)}:
     * the next {@code numIter} peptides of {@code rs}, or null when none of their precursors is left
     * to predict.
     */
    static File convertPeptideListToApdInput(ResultSet rs, String outputParquetBasename,
                                             ProgressReporter pr, int numIter, int minCharge, int maxCharge,
                                             PrecursorMzRange mzRange) {
        Path tmpCsv = null;
        String outputParquetPath = outputParquetBasename + ".parquet";
        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {

            //Beside the parquet it becomes: the results folder, never java.io.tmpdir. Deleted on
            //exit as well as below, because the catch exits before the finally can run.
            tmpCsv = apdCsvOf(outputParquetBasename);
            tmpCsv.toFile().deleteOnExit();

            // Prepare writer to CSV
            try (BufferedWriter writer = Files.newBufferedWriter(tmpCsv)) {
                writer.write("sequence,mods,mod_sites,charge,nce,instrument,modified,proteins,is_decoy\n");

                int i = 0;
                long written = 0;
                while (rs.next()) {
                    String peptide = rs.getString("peptide");
                    String proteins = rs.getString("proteins");
                    boolean isDecoy = rs.getBoolean("is_decoy");

                    // extract charge
                    String charge = "";
                    while (!peptide.isEmpty() && Character.isDigit(peptide.charAt(peptide.length() - 1))) {
                        charge = peptide.charAt(peptide.length() - 1) + charge;
                        peptide = peptide.substring(0, peptide.length() - 1);
                    }

                    PeptideFormatter pf = new PeptideFormatter(peptide, charge, "apdpred");
                    //the charge the list names, or each of the range: the server expands charges
                    //only for an input that names none, so a list with both would not be expanded
                    final int lo = charge.isEmpty() ? minCharge : Integer.parseInt(charge);
                    final int hi = charge.isEmpty() ? maxCharge : lo;
                    for (int z = lo; z <= hi; z++) {
                        if (!mzRange.admits(pf.getBase(), z)) {
                            continue;
                        }
                        writer.write(String.join(",",
                                pf.getStripped(),
                                pf.getAlphapeptdeepMods(),
                                pf.getModPositions(),
                                String.valueOf(z),
                                String.valueOf(NceConstants.getNCE()),
                                Constants.instrument,
                                pf.getLibrarytsv(),
                                //normalised like every other protein column MSBooster writes: the
                                //server reads a ';' here as "this peptide is shared" (see
                                //ProteinLabels), and a null column would otherwise be joined in as the
                                //text "null"
                                ProteinLabels.normalize(proteins),
                                String.valueOf(isDecoy)
                        ));
                        writer.write("\n");
                        written++;
                    }
                    pr.progress();
                    i += 1;
                    if (i >= numIter) {
                        break;
                    }
                }
                if (written == 0) {
                    return null;
                }
            }

            stmt.execute("CREATE TABLE tmp AS SELECT * FROM read_csv_auto('" +
                    tmpCsv.toString().replace("'", "''") + "')");
            stmt.execute("COPY tmp TO '" + outputParquetPath + "' (FORMAT PARQUET)");
            return new File(outputParquetPath);
        } catch (Exception e) {
            Print.printError("Error: " + e.getMessage());
            e.printStackTrace();
            System.exit(1);
        } finally {
            if (tmpCsv != null) {
                try { Files.deleteIfExists(tmpCsv); } catch (IOException ignored) {}
            }
        }
        return new File(outputParquetPath);
    }

    static void convertPeptideListToCsv(String peptideList, File csvFile) {
        printInfo("Converting peptide list to AlphaPeptDeep format");
        try (BufferedReader reader = new BufferedReader(new FileReader(peptideList));
             BufferedWriter writer = new BufferedWriter(new FileWriter(csvFile))
        ) {
            long lines = Files.lines(Paths.get(peptideList)).count() - 1;
            ProgressReporter pr = new ProgressReporter((int) lines);

            //skip old header, write new header
            String line = reader.readLine(); //peptide,proteins,is_decoy
            writer.write("sequence,mods,mod_sites,charge,nce,instrument,modified,proteins,is_decoy\n");
            while ((line = reader.readLine()) != null) {
                String[] lineSplit = line.split(",");

                String charge = "";
                while (Character.isDigit(lineSplit[0].charAt(lineSplit[0].length() - 1))) {
                    charge = lineSplit[0].charAt(lineSplit[0].length() - 1) + charge;
                    lineSplit[0] = lineSplit[0].substring(0, lineSplit[0].length() - 1);
                }

                PeptideFormatter pf = new PeptideFormatter(lineSplit[0], charge, "apdpred");
                if (charge.isEmpty()) {
                    writer.write(pf.getStripped() + "," + pf.getAlphapeptdeepMods() + "," +
                            pf.getModPositions() + "," + "," + NceConstants.getNCE() + "," +
                            Constants.instrument + "," + pf.getLibrarytsv() + "," +
                            lineSplit[1] + "," + lineSplit[2] + "\n");
                } else {
                    writer.write(pf.getStripped() + "," + pf.getAlphapeptdeepMods() + "," +
                            pf.getModPositions() + "," + charge + "," + NceConstants.getNCE() + "," +
                            Constants.instrument + "," + pf.getLibrarytsv() + "," +
                            lineSplit[1] + "," + lineSplit[2] + "\n");
                }
                pr.progress();
            }
        } catch (IOException e) {
            Print.printError("Error reading and writing input file for AlphaPeptDeep prediction: "
                    + e.getMessage());
            System.exit(1);
        }
    }

    static class EndJob extends Thread {
        private final String cancelUrlPath;
        public boolean ended = false;

        public EndJob(String cancelUrlPath) {
            this.cancelUrlPath = cancelUrlPath;
        }
        public void run() {
            if (!ended) {
                URL cancelUrl;
                try {
                    cancelUrl = new URL(cancelUrlPath);
                    HttpURLConnection connection = setUpConnection(cancelUrlPath, cancelUrl);
                    connection.connect();
                    InputStream responseStream = connection.getInputStream();
                    BufferedReader in = new BufferedReader(new InputStreamReader(responseStream));
                    String line;
                    while ((line = in.readLine()) != null) {
                        System.out.println(line);
                    }
                } catch (IOException e) {
                    throw new RuntimeException(e);
                }
            }
        }
    }

    /**
     * Map each peptide list's protein labels to gene labels, so no semicolon parsing is needed later.
     *
     * <p>The list is read as Parquet or as delimited text, by extension. The server path always has
     * Parquet; the local one writes its peptides as TSV for FragCast to read, and that file carries
     * the same {@code proteins} column, so it is the same question asked of a different container.
     */
    public static HashMap<String, String> mapProteinsListToGenes(String peptideListPath, HashMap<String, String> protToGene) {
        Print.printInfo("Mapping peptide list's proteins to genes");
        HashMap<String, String> finalMap = new HashMap<>();

        try (Connection conn = DriverManager.getConnection("jdbc:duckdb:");
             Statement stmt = conn.createStatement()) {

            String lower = peptideListPath.toLowerCase();
            //The delimiter is named rather than sniffed. A peptide list's protein column is full of
            //pipes, and on a short list a sniffer has more of those to go on than it has delimiters -
            //it then reads 'sp|P1|A_HUMAN' as three columns, and the run dies on "Referenced column
            //proteins not found". Only small jobs are affected, which is the worst size to fail at:
            //nothing about a 5-peptide list suggests it should behave differently from a 50000-peptide
            //one. The extension already says which delimiter it is.
            String reader = (lower.endsWith(".parquet") || lower.endsWith(".pq"))
                    ? "read_parquet('%s')"
                    : "read_csv('%s', header=true, auto_detect=true, delim='"
                        + (lower.endsWith(".csv") ? "," : "\\t") + "')";
            String query = String.format("SELECT proteins FROM " + reader,
                    peptideListPath.replace("'", "''"));

            try (ResultSet rs = stmt.executeQuery(query)) {
                while (rs.next()) {
                    //normalised for the same reason the writers normalise: this map is keyed by the
                    //protein label the predictor was given, so reading the column by a different rule
                    //than the writers would key it on something the library never contains
                    String proteins = ProteinLabels.normalize(rs.getString("proteins"));
                    if (proteins.isEmpty()) {
                        continue;
                    }

                    String[] shorthandProtein_gene = transformProteins(proteins, protToGene);
                    finalMap.put(shorthandProtein_gene[0], shorthandProtein_gene[1]);
                    addEachProtein(finalMap, shorthandProtein_gene[0], shorthandProtein_gene[1]);
                }
            }
        } catch (SQLException e) {
            throw new RuntimeException(e);
        }

        Print.printInfo("Mapped " + finalMap.size() + " protein labels to gene labels");
        return finalMap;
    }

    /**
     * Key a shared peptide's group by each of its proteins as well as by the group as a whole.
     *
     * <p>The group entry alone answers only the question the AlphaPeptDeep server asks. FragCast
     * names a library's {@code ProteinId} after the FIRST protein of the group, so the librarytsv
     * join sees {@code P1} where the map held {@code P1;P2}, misses, and a gene name silently
     * degrades to the accession it was supposed to replace. Every protein of the group is keyed, not
     * only the first, so the join does not depend on which one a predictor puts first.
     *
     * <p>The two strings are built in lockstep by {@link #transformProteins}, so their parts pair up
     * by position; a length that disagrees means something was not built that way, and is left alone
     * rather than paired up wrongly. A protein the list also carries on its own keeps that entry -
     * {@code putIfAbsent} never displaces one, and the standalone row's own {@code put} overwrites
     * whenever it is read - so nothing a group implies can outrank what a peptide states directly.
     */
    private static void addEachProtein(HashMap<String, String> finalMap, String shorthand, String genes) {
        if (!shorthand.contains(";")) {
            return;
        }
        String[] ids = shorthand.split(";");
        String[] geneNames = genes.split(";");
        if (ids.length != geneNames.length) {
            return;
        }
        for (int i = 0; i < ids.length; i++) {
            finalMap.putIfAbsent(ids[i], geneNames[i]);
        }
    }

    /**
     * A peptide's protein labels as the pair {shorthand accessions, gene names}, ';'-joined.
     *
     * <p>One protein and several are the same code deliberately. They used to be two branches, and
     * the branches drifted: only the several-protein one carried the decoy prefix over, so a peptide
     * sitting in a single decoy was keyed - and named - as though it were the target that decoy was
     * reversed from. Both predictors label a decoy by prefixing the accession they read out of its
     * header, so that key is one nothing in a library ever matches. Splitting on ';' yields one
     * element when there is no ';', which makes the two cases the same question.
     */
    private static String[] transformProteins(String proteins, HashMap<String, String> protToGene) {
        StringBuilder shorthandProteins = new StringBuilder();
        StringBuilder result = new StringBuilder();
        String[] labels = proteins.split(";");
        for (int i = 0; i < labels.length; i++) {
            if (i > 0) {
                shorthandProteins.append(";");
                result.append(";");
            }
            String label = labels[i].trim();
            String key = extractFromPipeSplit(label);
            //The prefix sits on the database token (rev_sp|P1|A_HUMAN), so an accession read out of
            //the header has lost it and has to have it put back. Only then: a label with nothing to
            //extract is returned whole, prefix included, and prefixing that again gives rev_rev_P1.
            String marker = !key.equals(label) && !Constants.decoyPrefix.isEmpty()
                    && label.startsWith(Constants.decoyPrefix)
                    ? Constants.decoyPrefix
                    : "";
            String gene = protToGene.get(key);
            shorthandProteins.append(marker).append(key);
            //A protein the FASTA does not name, or names with no gene, answers with its own accession
            //- the label is still right, it just says no more than the accession did.
            result.append(marker).append(gene == null || gene.isEmpty() ? key : gene);
        }
        return new String[]{shorthandProteins.toString(), result.toString()};
    }

    public static String extractFromPipeSplit(String value) {
        if (value.contains("|")) {
            String[] parts = value.split("\\|");
            if (parts.length >= 2) {
                return parts[1];
            }
        }
        // If no pipe or not enough parts, return original value
        return value;
    }

    /**
     * Write FragPipe's custom-modification string - {@code ;}-separated entries, each
     * {@code name@sites,composition,loss_composition,mass} - as the TSV that
     * {@link Constants#additionalModsFile} names, which the mod tables of
     * {@link peptideptmformatting.PTMhandler} read, and the server-side predictor and trainer upload.
     *
     * <p>The file has one row per {@code name@site} ({@link CustomMods#expand}): an entry for
     * {@code @STY} is written as three rows, one for {@code @*} as 20. The mod tables key a mod by its
     * one site, and so does every version of the prediction server, which read only the first residue
     * of a longer site or none of {@code *}. Each value is written trimmed, a composition as it stands -
     * isotopes such as {@code 2H(6)} included - as the mod tables read only the name and the mass.
     *
     * <p>A string that breaks the rules of the syntax is refused with FragCast's message, naming the
     * entry, and the run ends there: going on would leave a modification out of the tables, and the
     * peptides carrying it would be predicted unmodified without a word.
     */
    public static void customModsStringToTsv(String mods) {
        List<CustomMods.Entry> entries;
        try {
            entries = CustomMods.expand(mods);
        } catch (IllegalArgumentException e) {
            Print.printError("--custom-mods: " + e.getMessage());
            System.exit(1);
            return;
        }
        //hardcoded to write to path
        try {
            Path tempFile = Files.createTempFile("custom_mods_", ".tsv");
            tempFile.toFile().deleteOnExit();
            Constants.additionalModsFile = tempFile.toFile().getAbsolutePath();
            try (BufferedWriter writer = new BufferedWriter(new FileWriter(Constants.additionalModsFile))) {
                writer.write("mod_name\tcomposition\tmodloss_composition\tmod_mass\n");
                for (CustomMods.Entry entry : entries) {
                    writer.write(entry.nameAtSite() + "\t" + entry.composition() + "\t" + entry.loss() + "\t"
                            + entry.mass() + "\n");
                }
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.exit(1);
        }
    }
}
