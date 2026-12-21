package readers;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import readers.datareaders.ProteinHeaderParser;

// Headers are read by Philosopher's rules, with one of its own: any x|ACC|NAME first word is UniProt's.
public class ProteinHeaderParserTest {
    @Test
    public void testClassifyUniprot() {
        String header = "sp|P12345|PROT_HUMAN Protein description";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, type);
    }

    @Test
    public void testClassifyNCBI() {
        String header = "NP_001234567.1 tumor protein p53 [Homo sapiens]";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.NCBI, type);
    }

    @Test
    public void testClassifyEnsembl() {
        String header = "ENSP00000269305 pep chromosome:GRCh38";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.ENSEMBL, type);
    }

    @Test
    public void testClassifyCptacEnsembl() {
        //a CPTAC header has more fields than three; ENSP|ENST|ENSG alone is x|ACC|NAME, UniProt's
        String header = "ENSP00000379334.2|ENST00000395929.6|ENSG00000141510.17|TP53 Gene";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.CPTAC_ENSEMBL, type);
    }

    @Test
    public void testClassifyNextprot() {
        String header = "nxp|NX_P04637-1|TP53|Isoform 1 of Cellular tumor antigen p53";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.NEXTPROT, type);
    }

    @Test
    public void testClassifyWithDecoyTag() {
        String header = "rev_sp|P12345|PROT_HUMAN Protein description";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, type);
    }

    @Test
    public void testClassifyGeneric() {
        String header = "SomeRandomProtein12345 Description";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.GENERIC, type);
    }

    @Test
    public void testGetGeneNameUniprot() {
        String header = "sp|P12345|PROT_HUMAN Protein description GN=BRCA1 PE=1 SV=2";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.UNIPROT);
        assertEquals("BRCA1", geneName);
    }

    @Test
    public void testGetGeneNameNCBI() {
        String header = "NP_001234567.1 tumor protein p53 GN=TP53 [Homo sapiens]";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.NCBI);
        assertEquals("TP53", geneName);
    }

    @Test
    public void testGetGeneNameEnsembl() {
        String header = "ENSP00000269305 pep chromosome:GRCh38:17:43044295:43125483:1 gene:ENSG00000141510";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.ENSEMBL);
        assertEquals("ENSG00000141510", geneName);
    }

    @Test
    public void testGetGeneNameCptacEnsembl() {
        String header = "ENSP00000379334|ENST00000395929|ENSG00000141510.17|TP53";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.CPTAC_ENSEMBL);
        assertEquals("ENSG00000141510.17", geneName);
    }

    @Test
    public void testGetGeneNameNextprot() {
        String header = "nxp|NX_P04637|TP53|Tumor protein p53";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.NEXTPROT);
        assertEquals("TP53", geneName);
    }

    @Test
    public void testGetGeneNameTair() {
        String header = "AT1G01010 | Symbols: NAC001 | NAC domain protein | chr1:3760-5630";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.TAIR);
        //Philosopher's pattern keeps the space after "Symbols:", and so does its psm.tsv
        assertEquals(" NAC001", geneName);
    }

    @Test
    public void testGetGeneNameGeneric() {
        String header = "RandomProtein Description";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.GENERIC);
        assertEquals("", geneName);
    }

    @Test
    public void testGetGeneNameNoMatch() {
        String header = "sp|P12345|PROT_HUMAN Protein description without gene";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.UNIPROT);
        assertEquals("", geneName);
    }

    @Test
    public void testGetIDUniprot() {
        String header = "sp|P12345|PROT_HUMAN Protein description";
        String id = ProteinHeaderParser.getID(header, ProteinHeaderParser.DatabaseType.UNIPROT);
        assertEquals("P12345", id);
    }

    @Test
    public void testGetIDNCBI() {
        String header = "NP_001234567.1 tumor protein p53";
        String id = ProteinHeaderParser.getID(header, ProteinHeaderParser.DatabaseType.NCBI);
        assertEquals("NP_001234567.1", id);
    }

    @Test
    public void testGetIDEnsembl() {
        String header = "ENSP00000269305 pep chromosome:GRCh38";
        String id = ProteinHeaderParser.getID(header, ProteinHeaderParser.DatabaseType.ENSEMBL);
        assertEquals("ENSP00000269305", id);
    }

    @Test
    public void testGetIDNextprot() {
        String header = "nxp|NX_P04637-1|TP53|Isoform 1 of Cellular tumor antigen p53";
        String id = ProteinHeaderParser.getID(header, ProteinHeaderParser.DatabaseType.NEXTPROT);
        assertEquals("NX_P04637-1", id);
    }

    @Test
    public void testGetIDGeneric() {
        String header = "RandomProteinHeader";
        String id = ProteinHeaderParser.getID(header, ProteinHeaderParser.DatabaseType.GENERIC);
        assertEquals("RandomProteinHeader", id);
    }

    @Test
    public void testProcessHeaderUniprot() {
        String header = "sp|P12345|PROT_HUMAN Protein description GN=BRCA1 PE=1 SV=2";
        ProteinHeaderParser.ProteinRecord record = ProteinHeaderParser.processHeader(header, "rev_");

        assertEquals(header, record.originalHeader);
        assertEquals("sp|P12345|PROT_HUMAN", record.partHeader);
        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, record.dbType);
        assertEquals("P12345", record.id);
        assertEquals("BRCA1", record.geneName);
        assertFalse(record.isDecoy);
    }

    @Test
    public void testProcessHeaderWithDecoy() {
        String header = "rev_sp|P12345|PROT_HUMAN Decoy protein GN=BRCA1";
        ProteinHeaderParser.ProteinRecord record = ProteinHeaderParser.processHeader(header, "rev_");

        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, record.dbType);
        assertEquals("P12345", record.id);
        assertEquals("BRCA1", record.geneName);
        assertTrue(record.isDecoy);
    }

    @Test
    public void testProcessHeaderNCBI() {
        String header = "NP_000537.3 cellular tumor antigen p53 GN=TP53 [Homo sapiens]";
        ProteinHeaderParser.ProteinRecord record = ProteinHeaderParser.processHeader(header, "rev_");

        assertEquals(ProteinHeaderParser.DatabaseType.NCBI, record.dbType);
        assertEquals("NP_000537.3", record.id);
        assertEquals("TP53", record.geneName);
        assertFalse(record.isDecoy);
    }

    @Test
    public void testProcessHeaderEnsembl() {
        String header = "ENSP00000269305 pep chromosome:GRCh38:17:43044295:43125483:1 gene:ENSG00000141510";
        ProteinHeaderParser.ProteinRecord record = ProteinHeaderParser.processHeader(header, "rev_");

        assertEquals(ProteinHeaderParser.DatabaseType.ENSEMBL, record.dbType);
        assertEquals("ENSP00000269305", record.id);
        assertEquals("ENSG00000141510", record.geneName);
        assertFalse(record.isDecoy);
    }

    @Test
    public void testProcessHeaderNoSpaces() {
        String header = "sp|P12345|PROT_HUMAN";
        ProteinHeaderParser.ProteinRecord record = ProteinHeaderParser.processHeader(header, "rev_");

        assertEquals(header, record.partHeader);
    }

    @Test
    public void testMultipleGeneNamesUniprot() {
        String header = "sp|P12345|PROT_HUMAN Protein GN=GENE1 GN=GENE2 PE=1";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.UNIPROT);
        assertEquals("GENE1", geneName);
    }

    @Test
    public void testEnsemblGeneWithVersion() {
        String header = "ENSP00000379334 gene:ENSG00000141510.17 description";
        String geneName = ProteinHeaderParser.getGeneName(header, ProteinHeaderParser.DatabaseType.ENSEMBL);
        assertEquals("ENSG00000141510.17", geneName);
    }

    @Test
    public void testClassifyWithContaminantTag() {
        String header = "contam_sp|P12345|PROT_HUMAN Contaminant protein";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, type);
    }

    @Test
    public void testClassifyWithDecoyAndContaminantTags() {
        String header = "rev_contam_sp|P12345|PROT_HUMAN Decoy contaminant";
        ProteinHeaderParser.DatabaseType type = ProteinHeaderParser.classify(header, "rev_");
        assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, type);
    }

    @Test
    public void anyThreeFieldFirstWordIsUniProts() {
        for (String header : new String[]{"xx|P4|D_HUMAN Protein D GN=GENED", "nxp|NX_P04637|TP53 Tumor protein p53",
                "rev_contam_xx|P4|D_HUMAN Protein D GN=GENED"}) {
            assertEquals(ProteinHeaderParser.DatabaseType.UNIPROT, ProteinHeaderParser.classify(header, "rev_"), header);
        }
        assertEquals("P4", ProteinHeaderParser.proteinId("xx|P4|D_HUMAN Protein D GN=GENED", "rev_"));
        assertEquals("GENED", ProteinHeaderParser.geneOrProteinId("xx|P4|D_HUMAN Protein D GN=GENED", "rev_"));
        //four fields, or an empty accession, is not x|ACC|NAME
        assertEquals(ProteinHeaderParser.DatabaseType.GENERIC, ProteinHeaderParser.classify("a|b|c|d", "rev_"));
        assertEquals(ProteinHeaderParser.DatabaseType.GENERIC, ProteinHeaderParser.classify("a||c", "rev_"));
    }

    @Test
    public void aHeaderWithNoGeneIsNamedByItsProteinId() {
        assertEquals("BRCA1", ProteinHeaderParser.geneOrProteinId("sp|P12345|PROT_HUMAN Protein GN=BRCA1 PE=1", "rev_"));
        assertEquals("P00974", ProteinHeaderParser.geneOrProteinId("sp|P00974|BPT1_BOVIN Pancreatic trypsin inhibitor OS=Bos taurus", "rev_"));
        assertEquals("NP_000537.3", ProteinHeaderParser.geneOrProteinId("NP_000537.3 cellular tumor antigen p53 [Homo sapiens]", "rev_"));
        //a header Philosopher reads no Protein ID from has the whole header as one; its gene is its first word
        assertEquals("nuORF_7 chr1:100-200 uORF", ProteinHeaderParser.proteinId("nuORF_7 chr1:100-200 uORF", "rev_"));
        assertEquals("nuORF_7", ProteinHeaderParser.geneOrProteinId("nuORF_7 chr1:100-200 uORF", "rev_"));
        assertEquals("a|b|c|d", ProteinHeaderParser.geneOrProteinId("a|b|c|d", "rev_"));
    }
}
