package readers.datareaders;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * FASTA header rules every FragPipe tool shares: Philosopher's ({@code lib/dat/db.go}: {@code Classify},
 * {@code getID}, {@code getGeneName}), where every first word of exactly three {@code |} fields,
 * {@code x|ACC|NAME}, reads as UniProt's whatever its first field, and a protein whose header names no
 * gene takes its Protein ID as its gene ({@link #geneOrProteinId}). Philosopher, FragDIA
 * ({@code crates/fd-core/src/output/fasta.rs}) and FragCast ({@code src/protein_names.rs}) read headers
 * the same way: change them together.
 */
public class ProteinHeaderParser {

    public enum DatabaseType {
        UNIPROT, NCBI, CPTAC_ENSEMBL, ENSEMBL, UNIREF, TAIR, NEXTPROT, GENERIC
    }

    public static class ProteinRecord {
        public String originalHeader;
        public String partHeader;
        public String id;
        String entryName;
        public String geneName;
        String proteinName;
        String organism;
        public DatabaseType dbType;
        public boolean isDecoy;
    }

    //Philosopher's patterns, with its \s and [[:graph:]] spelled out: Go's \s is [\t\n\f\r ], and
    //[[:graph:]] is the printable ASCII other than the space
    private static final String S = "[\\t\\n\\f\\r ]";
    private static final Pattern GENE_NAME_ENSEMBL = Pattern.compile("(ENSG[0-9]{1,11}\\.?[0-9]?[0-9]?)");
    private static final Pattern GENE_NAME_NCBI = Pattern.compile("GN=(.+)" + S + "[\\[|OX=GNPE$]");
    private static final Pattern GENE_NAME_UNIPROT = Pattern.compile("GN=([!-~]+)");
    //keeps the space after "Symbols:", as Philosopher's does
    private static final Pattern GENE_NAME_TAIR = Pattern.compile("\\|" + S + "Symbols:(.+?)" + S + "\\|");

    private static final Pattern ID_UNIPROT = Pattern.compile("[sp|tr]\\|(.+?)\\|");
    private static final Pattern ID_NCBI = Pattern.compile("([0-9A-Za-z_]{2}_[0-9]{1,10}\\.?([0-9]{1,2})?)");
    private static final Pattern ID_ENSEMBL = Pattern.compile("(ENSP[^|\\t\\n\\f\\r ]+)");
    private static final Pattern ID_UNIREF = Pattern.compile("(UniRef[0-9A-Za-z_]+)");
    private static final Pattern ID_TAIR = Pattern.compile("^(AT.+)" + S + "\\|" + S + "Symbols");
    private static final Pattern ID_NEXTPROT = Pattern.compile("nxp\\|(.+?)\\|");
    private static final Pattern TAIR = Pattern.compile(
            "^AT.+" + S + "\\|" + S + "Symbols:[^|]+" + S + "\\|" + S + "[^|]+" + S + "\\|");

    /** A header's or an id's first word: the text before the first whitespace. */
    public static String firstWord(String header) {
        final String h = header.trim();
        for (int i = 0; i < h.length(); i++) {
            if (Character.isWhitespace(h.charAt(i))) {
                return h.substring(0, i);
            }
        }
        return h;
    }

    /**
     * The {@code ACC} and {@code NAME} of an id of exactly three {@code |} fields, {@code x|ACC|NAME},
     * whatever its first field ({@code sp}, {@code tr}, {@code rev_sp}, {@code CUSTOM1}); null for any
     * other id, or an empty {@code ACC}.
     */
    static String[] threeFields(String id) {
        final String[] fields = id.split("\\|", -1);
        if (fields.length != 3 || fields[1].isEmpty()) {
            return null;
        }
        return new String[]{fields[1], fields[2]};
    }

    public static DatabaseType classify(String header, String decoyTag) {
        String seq = header;
        if (!decoyTag.isEmpty() && seq.startsWith(decoyTag)) {
            seq = seq.substring(decoyTag.length());
        }
        if (seq.startsWith("contam_")) {
            seq = seq.substring(7);
        }
        if (!decoyTag.isEmpty() && seq.startsWith(decoyTag)) {
            seq = seq.substring(decoyTag.length());
        }

        if (seq.startsWith("sp|") || seq.startsWith("tr|") || seq.startsWith("db|")) {
            return DatabaseType.UNIPROT;
        } else if (threeFields(firstWord(seq)) != null) {
            //the one rule Philosopher does not have: x|ACC|NAME is UniProt's whatever its first field
            return DatabaseType.UNIPROT;
        } else if (seq.startsWith("AP_") || seq.startsWith("NP_") ||
                   seq.startsWith("YP_") || seq.startsWith("XP_") ||
                   seq.startsWith("ZP") || seq.startsWith("WP_")) {
            return DatabaseType.NCBI;
        } else if (seq.contains("ENSP") && seq.contains("|ENST") && seq.contains("|ENSG")) {
            return DatabaseType.CPTAC_ENSEMBL;
        } else if (seq.startsWith("ENSP")) {
            return DatabaseType.ENSEMBL;
        } else if (seq.startsWith("UniRef")) {
            return DatabaseType.UNIREF;
        } else if (seq.startsWith("AT")) {
            if (TAIR.matcher(seq).find()) {
                return DatabaseType.TAIR;
            }
        } else if (seq.startsWith("nxp")) {
            return DatabaseType.NEXTPROT;
        }

        return DatabaseType.GENERIC;
    }

    public static String getGeneName(String header, DatabaseType dbType) {
        Pattern pattern = null;

        switch (dbType) {
            case ENSEMBL:
            case CPTAC_ENSEMBL:
                pattern = GENE_NAME_ENSEMBL;
                break;
            case NCBI:
                pattern = GENE_NAME_NCBI;
                break;
            case UNIPROT:
                pattern = GENE_NAME_UNIPROT;
                break;
            case TAIR:
                pattern = GENE_NAME_TAIR;
                break;
            case NEXTPROT:
                String[] parts = header.split("\\|");
                if (parts.length > 2) {
                    return parts[2].replaceAll("^ +| +$", "");
                }
                return "";
            case UNIREF:
            case GENERIC:
            default:
                return "";
        }

        Matcher matcher = pattern.matcher(header);
        if (matcher.find()) {
            return matcher.group(1);
        }

        return "";
    }

    public static String getID(String header, DatabaseType dbType) {
        Pattern pattern = null;

        switch (dbType) {
            case UNIPROT:
                final String[] split = threeFields(firstWord(header));
                if (split != null) {
                    return split[0];
                }
                pattern = ID_UNIPROT;
                break;
            case NCBI:
                pattern = ID_NCBI;
                break;
            case ENSEMBL:
            case CPTAC_ENSEMBL:
                pattern = ID_ENSEMBL;
                break;
            case UNIREF:
                pattern = ID_UNIREF;
                break;
            case TAIR:
                pattern = ID_TAIR;
                break;
            case NEXTPROT:
                pattern = ID_NEXTPROT;
                break;
            case GENERIC:
            default:
                return header;
        }

        Matcher matcher = pattern.matcher(header);
        if (matcher.find()) {
            return matcher.group(1);
        }

        return header;
    }

    /**
     * The gene of a FASTA header, or of an id alone, as Philosopher names it: the header's gene
     * ({@link #getGeneName}), else its Protein ID ({@link #getID}), else its first word where the
     * Protein ID is the whole header (a nuORF's, a smORF's). Every protein has one: {@code P00974} for
     * {@code sp|P00974|BPT1_BOVIN} without {@code GN=}.
     */
    public static String geneOrProteinId(String header, String decoyTag) {
        final String h = header.trim();
        final DatabaseType db = classify(h, decoyTag);
        final String gene = getGeneName(h, db);
        if (!gene.isEmpty()) {
            return gene;
        }
        final String id = getID(h, db);
        return id.equals(h) ? firstWord(h) : id;
    }

    /** The Protein ID of a FASTA header, or of an id alone ({@link #getID}). */
    public static String proteinId(String header, String decoyTag) {
        final String h = header.trim();
        return getID(h, classify(h, decoyTag));
    }

    public static ProteinRecord processHeader(String header, String decoyTag) {
        ProteinRecord record = new ProteinRecord();

        record.originalHeader = header;
        int idx = header.indexOf(" ");
        record.partHeader = (idx == -1) ? header : header.substring(0, idx);

        record.isDecoy = !decoyTag.isEmpty() && header.startsWith(decoyTag);
        record.dbType = classify(header, decoyTag);
        record.id = getID(header, record.dbType);
        record.geneName = getGeneName(header, record.dbType);

        return record;
    }
}
