package transferlearn;

import allconstants.Constants;
import allconstants.NceConstants;
import com.google.gson.Gson;
import com.google.gson.reflect.TypeToken;
import org.duckdb.DuckDBAppender;
import org.duckdb.DuckDBConnection;
import peptideptmformatting.CustomMods;
import peptideptmformatting.PeptideFormatter;
import readers.datareaders.ProteinNames;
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
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.stream.Collectors;

import static utils.Print.printInfo;

public class Helpers {
    /**
     * A library's 19 columns, in order, with their DuckDB types: FragSpecLib's library.tsv, and the
     * first 19 columns of its library.parquet. Every predicted library is written in it, TSV and
     * Parquet alike, whichever predictor made it: FragCast writes it itself, and the AlphaPeptDeep
     * server's 15 columns are converted into it ({@link #librarySelect}). The numbers are in the
     * server's types - the ion mobility a float, which is what the server writes whenever it predicts
     * one, and the only type FragDIA takes one in. The experimental retention time is a float, as
     * FragSpecLib writes its measured one; a predicted library's is null.
     */
    static final String[][] LIBRARY_SCHEMA = {
            {"PrecursorMz", "FLOAT"}, {"ProductMz", "FLOAT"}, {"Annotation", "VARCHAR"},
            {"ProteinId", "VARCHAR"}, {"GeneName", "VARCHAR"}, {"PeptideSequence", "VARCHAR"},
            {"ModifiedPeptideSequence", "VARCHAR"}, {"PrecursorCharge", "SMALLINT"},
            {"LibraryIntensity", "FLOAT"}, {"NormalizedRetentionTime", "FLOAT"},
            {"PrecursorIonMobility", "FLOAT"}, {"FragmentType", "VARCHAR"},
            {"FragmentCharge", "SMALLINT"}, {"FragmentSeriesNumber", "SMALLINT"},
            {"FragmentLossType", "VARCHAR"}, {"AverageExperimentalRetentionTime", "FLOAT"},
            {"AllMappedProteins", "VARCHAR"}, {"AllMappedGenes", "VARCHAR"}, {"Proteotypic", "SMALLINT"}};

    /** The column naming a peptide's leading protein, which every library carries. */
    private static final String PROTEIN_ID = "ProteinId";

    /** The column naming its gene; FragCast writes it, the server does not. */
    private static final String GENE_NAME = "GeneName";

    /** The four columns naming a peptide's proteins and genes, in {@link ProteinNames#resolve}'s order. */
    private static final List<String> PROTEIN_COLUMNS =
            Arrays.asList(PROTEIN_ID, GENE_NAME, "AllMappedProteins", "AllMappedGenes");

    /**
     * The experimental retention time FragSpecLib's library carries and a predicted one has none of.
     * A library.tsv writes it as {@code ""}, the cell it has always held: DuckDB writes an empty text
     * as {@code ""} and a null as nothing at all.
     */
    private static final String AVERAGE_EXPERIMENTAL_RT = "AverageExperimentalRetentionTime";

    /** The table {@link #loadNames} puts each predicted peptide's protein columns in. */
    static final String NAMES = "protein_names";

    /** The alias a library is read under, so a column of it cannot be taken for a select alias. */
    private static final String SOURCE = "lib";

    /**
     * A library's rows in {@link #LIBRARY_SCHEMA}, as a select list over a library whose columns are
     * {@code columns}, read as {@link #SOURCE} ({@link #libraryFrom}).
     *
     * <p>Where {@code named}, the library names no gene - the AlphaPeptDeep server's, whose ProteinId
     * is the second {@code |} field of each protein, so that every nuORF of one gene shares one - and
     * its four protein columns come from {@link #NAMES}, joined on PeptideSequence as {@code n}. A
     * peptide that table lacks keeps its ProteinId, and so does a protein column of a library that has
     * none, named or not. A library without the experimental retention time - the server predicts
     * none - has it null. Every other column is the library's, and one it lacks fails the select,
     * naming the column.
     *
     * <p>For the Parquet library ({@code tsv} false) every column is cast to its type, which costs
     * nothing where it has it already. A float column that arrives as text has its empty cells read as
     * null - DuckDB refuses to cast {@code ''} to a float, and an older FragCast wrote
     * {@code AverageExperimentalRetentionTime} as nothing but {@code ''}; any other text still has to
     * be a number. For a library.tsv nothing is cast, and the experimental retention time is written as
     * {@code ""} ({@link #AVERAGE_EXPERIMENTAL_RT}). Each column is named through {@link #SOURCE}:
     * unqualified, a column the file lacks would bind to the alias of the same name being defined.
     */
    static String librarySelect(Map<String, String> columns, boolean named, boolean tsv) {
        final StringBuilder select = new StringBuilder();
        for (String[] column : LIBRARY_SCHEMA) {
            final String name = column[0];
            final String source = SOURCE + '.' + name;
            final String proteinId = SOURCE + '.' + PROTEIN_ID;
            String value;
            if (named && PROTEIN_COLUMNS.contains(name)) {
                value = "COALESCE(n." + name + ", " + (columns.containsKey(name) ? source : proteinId) + ")";
            } else if (!columns.containsKey(name) && PROTEIN_COLUMNS.contains(name)) {
                value = proteinId;
            } else if (!columns.containsKey(name) && AVERAGE_EXPERIMENTAL_RT.equals(name)) {
                value = "NULL";
            } else {
                final boolean emptyTextIsNull = !tsv && column[1].equals("FLOAT") && "VARCHAR".equals(columns.get(name));
                value = emptyTextIsNull ? "NULLIF(" + source + ", '')" : source;
            }
            if (!tsv) {
                value = "CAST(" + value + " AS " + column[1] + ")";
            } else if (AVERAGE_EXPERIMENTAL_RT.equals(name)) {
                value = "COALESCE(CAST(" + value + " AS VARCHAR), '')";
            }
            if (select.length() > 0) {
                select.append(", ");
            }
            select.append(value).append(" AS ").append(name);
        }
        return select.toString();
    }

    /**
     * Where a library's rows are read from, as the clause that follows the select list: the file, as
     * {@link #SOURCE}, and where {@code named}, joined to {@link #NAMES} and put back in the file's
     * order, which a join does not keep and a library's fragments of one precursor have to.
     */
    static String libraryFrom(String parquet, boolean named) {
        if (!named) {
            return " FROM read_parquet('" + sqlPath(parquet) + "') " + SOURCE;
        }
        return " FROM read_parquet('" + sqlPath(parquet) + "', file_row_number = true) " + SOURCE +
                " LEFT JOIN " + NAMES + " n ON n.sequence = " + SOURCE + ".PeptideSequence" +
                " ORDER BY " + SOURCE + ".file_row_number";
    }

    /**
     * Whether a library whose columns are {@code columns} is named from {@link #NAMES}: it names no gene,
     * and the connection holds that table.
     */
    static boolean named(Statement stmt, Map<String, String> columns) throws SQLException {
        if (columns.containsKey(GENE_NAME)) {
            return false;
        }
        try (ResultSet rs = stmt.executeQuery(
                "SELECT COUNT(*) FROM duckdb_tables() WHERE table_name = '" + NAMES + "'")) {
            rs.next();
            return rs.getLong(1) > 0;
        }
    }

    /**
     * The library's columns and their DuckDB types, in file order. Describing a Parquet file reads
     * its footer and none of its rows, so asking costs milliseconds whatever the library's size.
     */
    static Map<String, String> columnTypes(Statement stmt, String parquet) throws SQLException {
        final Map<String, String> columns = new LinkedHashMap<>();
        try (ResultSet rs = stmt.executeQuery("DESCRIBE SELECT * FROM read_parquet('" + sqlPath(parquet) + "')")) {
            while (rs.next()) {
                columns.put(rs.getString("column_name"), rs.getString("column_type"));
            }
        }
        return columns;
    }

    /**
     * Fills {@link #NAMES} with each predicted peptide's protein columns ({@link ProteinNames#resolve}),
     * for {@link #librarySelect} to name the AlphaPeptDeep server's library from: the {@code sequence}
     * and {@code proteins} of every Parquet file the server was sent, named from {@code fasta} when it
     * is not empty. A peptide listed more than once keeps the proteins it is first listed with.
     */
    static void loadNames(Connection conn, File[] inputs, String fasta) throws SQLException, IOException {
        final Map<String, String> proteinsOf = new LinkedHashMap<>();
        try (Statement stmt = conn.createStatement()) {
            for (File input : inputs) {
                try (ResultSet rs = stmt.executeQuery("SELECT sequence, proteins FROM read_parquet('" +
                        sqlPath(input.getAbsolutePath()) + "')")) {
                    while (rs.next()) {
                        proteinsOf.putIfAbsent(rs.getString(1), ProteinLabels.normalize(rs.getString(2)));
                    }
                }
            }
            final ProteinNames names = new ProteinNames(proteinsOf.values(), fasta, Constants.decoyPrefix);
            stmt.execute("CREATE OR REPLACE TABLE " + NAMES + " (sequence VARCHAR, ProteinId VARCHAR, " +
                    "GeneName VARCHAR, AllMappedProteins VARCHAR, AllMappedGenes VARCHAR)");
            try (DuckDBAppender appender = conn.unwrap(DuckDBConnection.class)
                    .createAppender(DuckDBConnection.DEFAULT_SCHEMA, NAMES)) {
                for (Map.Entry<String, String> entry : proteinsOf.entrySet()) {
                    appender.beginRow().append(entry.getKey());
                    for (String column : names.resolve(entry.getValue())) {
                        appender.append(column);
                    }
                    appender.endRow();
                }
            }
        }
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
    static void writeLibraryTsv(String parquet, String tsv, Connection conn) throws SQLException {
        try (Statement stmt = conn.createStatement()) {
            stmt.execute(libraryCopy(stmt, parquet, Paths.get(tsv).toAbsolutePath(), true));
        }
    }

    /**
     * Appends {@code parquet} to the library {@code tsv} - the server path, whose library is named
     * from {@link #NAMES} when {@link #loadNames} filled it on {@code conn}.
     *
     * <p>The server predicts one job of 500000 peptides at a time, and each downloaded chunk joins
     * the one library as it arrives. COPY cannot append, so the chunk is staged first - beside the
     * library (see {@link #chunkOf}), never in {@code java.io.tmpdir} - then appended and removed.
     * The first chunk's staging carries the header; the later ones join under it.
     */
    static void convertParquetToLibraryTsv(String parquet, String tsv, Connection conn)
            throws SQLException, IOException {
        try (Statement stmt = conn.createStatement()) {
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

    /**
     * The COPY that writes {@code parquet}'s rows to {@code target} as library.tsv rows, in
     * {@link #LIBRARY_SCHEMA} ({@link #librarySelect}). The header, when asked for, is the select
     * list's own names, so it cannot fall out of step with the columns. USE_TMP_FILE false: DuckDB
     * otherwise writes a tmp_<name> sibling and renames it whenever the target already exists, as a
     * stale chunk does.
     */
    private static String libraryCopy(Statement stmt, String parquet, Path target, boolean header)
            throws SQLException {
        final Map<String, String> columns = columnTypes(stmt, parquet);
        final boolean named = named(stmt, columns);
        return "COPY (SELECT " + librarySelect(columns, named, true) + libraryFrom(parquet, named) +
                ") TO '" + sqlPath(target.toString()) + "' (FORMAT CSV, DELIMITER '\t', HEADER " + header +
                ", USE_TMP_FILE false);";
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
