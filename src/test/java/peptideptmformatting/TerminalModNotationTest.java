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

package peptideptmformatting;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

import allconstants.Constants;
import koinaclasses.KoinaModelRegistry;
import koinaclasses.KoinaModelSpec;
import koinaclasses.KoinaPreCheck;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import readers.datareaders.PinReader;
import testutils.KoinaGolden;
import testutils.KoinaGolden.Case;
import testutils.KoinaGolden.Psm;

// A spectral library's ModifiedPeptideSequence is in the FragPipe notation: an N-term mod after an n and a C-term mod
// after a c, as in n(UniMod:1)PEPTIDEK and PEPTIDEKc(UniMod:2), and a mass without a UniMod code signed and to 4
// decimals, as [+42.0106]. These pin the three places MSBooster meets that notation: the peptide it sends FragCast to
// predict a library, the modified column it sends the prediction server, and the key a library's sequence is read
// back under, which has to be the pin's own, whether the library writes n and c, an older library's '_' or '.', or
// no marker.
class TerminalModNotationTest {
    private static String originalUnimodObo;

    @BeforeAll
    static void loadUnimodObo() throws Exception {
        originalUnimodObo = Constants.unimodObo;
        Constants.unimodObo = Paths.get(Objects.requireNonNull(
                TerminalModNotationTest.class.getResource("/unimod.obo")).toURI()).toString();
        PTMhandler.setUnimodObo();
        Constants.unimodObo = originalUnimodObo;
    }

    @BeforeEach
    void resetFoundUnimods() {
        //the library.tsv notation prefers a code found before, so each case starts from none
        PeptideFormatter.foundUnimods.clear();
    }

    private static PeptideFormatter pin(String peptide) {
        return new PeptideFormatter("K." + peptide + ".R", 2, "pin");
    }

    private static PeptideFormatter peptideList(String peptide) {
        return new PeptideFormatter(peptide, 2, "apdpred");
    }

    //how ParquetSpeclibReader reads a library's sequence: (UniMod:N) in brackets, then the unimod.obo format
    private static String libraryKey(String modifiedSequence) {
        String bracketed = modifiedSequence.replaceAll("\\(UniMod:(\\d+)\\)", "[UniMod:$1]");
        return new PeptideFormatter(bracketed, 2, "unimod.obo").getBaseCharge();
    }

    // --- the peptide FragCast is sent to predict a library ---------------------------------------

    @Test
    void anNtermModKeepsItsN() {
        assertEquals("n[42.0106]PEPTIDEK", pin("n[42.0106]PEPTIDEK").getLibraryInput());
        assertEquals("n[42.0106]PEPTIDEK", peptideList("n[42.0106]PEPTIDEK").getLibraryInput());
    }

    @Test
    void aCtermModKeepsItsC() {
        assertEquals("PEPTIDEKc[-0.9840]", pin("PEPTIDEKc[-0.9840]").getLibraryInput());
        assertEquals("PEPTIDEKc[-0.9840]", peptideList("PEPTIDEKc[-0.9840]").getLibraryInput());
    }

    @Test
    void bothTerminalModsKeepTheirMarkers() {
        assertEquals("n[42.0106]PEPTIDEKc[-0.9840]", pin("n[42.0106]PEPTIDEKc[-0.9840]").getLibraryInput());
        assertEquals("n[42.0106]PEPTIDEKc[-0.9840]",
                peptideList("n[42.0106]PEPTIDEKc[-0.9840]").getLibraryInput());
    }

    // the last residue's own mod stays on the residue, and the C-term mod after it keeps its c; the first residue's
    // own mod follows it, after the N-term mod
    @Test
    void aModOfATerminalResidueStaysOnTheResidue() {
        assertEquals("PEPTIDEK[114.0429]c[-0.9840]", pin("PEPTIDEK[114.0429]c[-0.9840]").getLibraryInput());
        assertEquals("PEPTIDEK[114.0429]c[-0.9840]",
                peptideList("PEPTIDEK[114.0429]c[-0.9840]").getLibraryInput());
        assertEquals("n[42.0106]M[15.9949]PEPTIDEK", pin("n[42.0106]M[15.9949]PEPTIDEK").getLibraryInput());
        assertEquals("n[42.0106]M[15.9949]PEPTIDEK",
                peptideList("n[42.0106]M[15.9949]PEPTIDEK").getLibraryInput());
    }

    // MSFragger writes a terminal mass that rounds to zero as n[0.0000] or c[0.0000]: no mod, so no marker
    @Test
    void aZeroTerminalModGetsNoMarker() {
        assertEquals("PEPTIDEK", pin("PEPTIDEKc[0.0000]").getLibraryInput());
        assertEquals("PEPTIDEK", pin("n[0.0000]PEPTIDEK").getLibraryInput());
        assertEquals("PEPTIDEK", peptideList("n[0.0000]PEPTIDEKc[0.0000]").getLibraryInput());
        assertEquals("PEPTIDEK[114.0429]", pin("PEPTIDEK[114.0429]c[0.0000]").getLibraryInput());
        assertEquals("n[42.0106]PEPTIDEK", peptideList("n[42.0106]PEPTIDEKc[0.0000]").getLibraryInput());
        assertEquals("PEPTIDEKc[-0.9840]", pin("n[0.0000]PEPTIDEKc[-0.9840]").getLibraryInput());
        assertEquals("PEPM[15.9949]TIDEK", peptideList("n[0.0000]PEPM[15.9949]TIDEK").getLibraryInput());
    }

    @Test
    void residueModsAreWrittenAsTheBasePeptideHasThem() {
        assertEquals("PEPM[15.9949]TIDEK", pin("PEPM[15.9949]TIDEK").getLibraryInput());
        assertEquals("PEPC[280.1899]TIDEK", pin("PEPC[280.1899]TIDEK").getLibraryInput());
        assertEquals("PEPTIDEK", pin("PEPTIDEK").getLibraryInput());
    }

    // the base peptide keys every prediction to its PSMs, and is what rescoring sends FragCast, so it is the same as
    // it always was
    @Test
    void theBasePeptideKeepsNoMarker() {
        PeptideFormatter pf = pin("n[42.0106]PEPTIDEK[114.0429]c[-0.9840]");
        assertEquals("[42.0106]PEPTIDEK[114.0429][-0.9840]", pf.getBase());
        assertEquals("[42.0106]PEPTIDEK[114.0429][-0.9840]", peptideList("n[42.0106]PEPTIDEK[114.0429]c[-0.9840]")
                .getBase());
        assertEquals("PEPTIDEK", pin("PEPTIDEKc[0.0000]").getBase());
        assertEquals("PEPTIDEK", pin("n[0.0000]PEPTIDEK").getBase());
    }

    // a peptide read from any other format has no n or c to keep
    @Test
    void anotherFormatGivesItsBasePeptide() {
        assertEquals("[42.0106]PEPTIDEK[-0.9840]",
                new PeptideFormatter("[42.0106]PEPTIDEK[-0.9840]", 2, "base").getLibraryInput());
    }

    // --- the key a library's sequence is read back under -----------------------------------------

    @Test
    void aMarkerOutsideAModIsTakenOut() {
        assertEquals("(UniMod:1)PEPTIDEK(UniMod:2)",
                PTMhandler.withoutTerminalMarkers("n(UniMod:1)PEPTIDEKc(UniMod:2)"));
        assertEquals("[UniMod:1]PEPTIDEK[UniMod:2]",
                PTMhandler.withoutTerminalMarkers("n[UniMod:1]PEPTIDEKc[UniMod:2]"));
        assertEquals("PEPTIDEK(UniMod:121)(UniMod:2)",
                PTMhandler.withoutTerminalMarkers("PEPTIDEK(UniMod:121)c(UniMod:2)"));
        assertEquals("(UniMod:1)M(UniMod:35)PEPTIDEK",
                PTMhandler.withoutTerminalMarkers("n(UniMod:1)M(UniMod:35)PEPTIDEK"));
        //an older library's markers
        assertEquals("(UniMod:1)PEPTIDEK(UniMod:2)",
                PTMhandler.withoutTerminalMarkers("_(UniMod:1)PEPTIDEK_(UniMod:2)"));
        assertEquals("[UniMod:1]PEPTIDEK[UniMod:2]",
                PTMhandler.withoutTerminalMarkers(".[UniMod:1]PEPTIDEK.[UniMod:2]"));
        assertEquals("PEPTIDEK(UniMod:121)(UniMod:2)",
                PTMhandler.withoutTerminalMarkers("PEPTIDEK(UniMod:121)_(UniMod:2)"));
    }

    @Test
    void theDotAndSignOfAMassAreKept() {
        assertEquals("[+42.0106]PEPTIDEK[-0.9840]",
                PTMhandler.withoutTerminalMarkers("n[+42.0106]PEPTIDEKc[-0.9840]"));
        assertEquals("[+42.0106]PEPTIDEK[-0.9840]",
                PTMhandler.withoutTerminalMarkers("_[+42.0106]PEPTIDEK_[-0.9840]"));
        assertEquals("[42.0106]PEPTIDEK[-0.984]", PTMhandler.withoutTerminalMarkers(".[42.0106]PEPTIDEK.[-0.984]"));
        assertEquals("PEPM[+15.9949]TIDEK", PTMhandler.withoutTerminalMarkers("PEPM[+15.9949]TIDEK"));
        assertEquals("PEPTIDEK", PTMhandler.withoutTerminalMarkers("PEPTIDEK"));
    }

    // UniMod has lowercase letters, and a mod's name can have an n or c before a bracket of its own: a marker is an n
    // or c outside every bracket, right before one opens, and an n only as the first character
    @Test
    void aLetterInsideAModOrNotBeforeOneIsKept() {
        assertEquals("(UniMod:1)PEPTIDEK", PTMhandler.withoutTerminalMarkers("n(UniMod:1)PEPTIDEK"));
        assertEquals("[Acetyl (Protein N-term)]PEPTIDEK",
                PTMhandler.withoutTerminalMarkers("n[Acetyl (Protein N-term)]PEPTIDEK"));
        assertEquals("PEPTIDEK[Amidated (Protein C-term)]",
                PTMhandler.withoutTerminalMarkers("PEPTIDEKc[Amidated (Protein C-term)]"));
        assertEquals("[Abc(n)]PEPTIDEK", PTMhandler.withoutTerminalMarkers("[Abc(n)]PEPTIDEK"));
        assertEquals("nPEPTIDEKc", PTMhandler.withoutTerminalMarkers("nPEPTIDEKc"));
        assertEquals("PEPn[+1.0000]TIDEK", PTMhandler.withoutTerminalMarkers("PEPn[+1.0000]TIDEK"));
    }

    @Test
    void anNtermModKeysAsThePinDoesWhateverItsMarker() {
        String pinKey = pin("n[42.0106]PEPTIDEK").getBaseCharge();
        assertEquals(pinKey, libraryKey("n(UniMod:1)PEPTIDEK"));
        assertEquals(pinKey, libraryKey("n[+42.0106]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("n[42.0106]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("n[+42.010567]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("_(UniMod:1)PEPTIDEK"));
        assertEquals(pinKey, libraryKey(".(UniMod:1)PEPTIDEK"));
        assertEquals(pinKey, libraryKey("(UniMod:1)PEPTIDEK"));
        assertEquals(pinKey, libraryKey("_[+42.0106]PEPTIDEK"));
        assertEquals(pinKey, libraryKey(".[42.0106]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("[42.0106]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("_[+42.010567]PEPTIDEK"));
    }

    @Test
    void aCtermModKeysAsThePinDoesWhateverItsMarker() {
        String pinKey = pin("PEPTIDEKc[-0.9840]").getBaseCharge();
        assertEquals(pinKey, libraryKey("PEPTIDEKc(UniMod:2)"));
        assertEquals(pinKey, libraryKey("PEPTIDEKc[-0.9840]"));
        assertEquals(pinKey, libraryKey("PEPTIDEKc[-0.984016]"));
        assertEquals(pinKey, libraryKey("PEPTIDEK_(UniMod:2)"));
        assertEquals(pinKey, libraryKey("PEPTIDEK.(UniMod:2)"));
        assertEquals(pinKey, libraryKey("PEPTIDEK(UniMod:2)"));
        assertEquals(pinKey, libraryKey("PEPTIDEK_[-0.9840]"));
        assertEquals(pinKey, libraryKey("PEPTIDEK.[-0.984]"));
        assertEquals(pinKey, libraryKey("PEPTIDEK[-0.984016]"));
        //a mass with no UniMod code, signed or not
        String massKey = pin("PEPTIDEKc[-12.3456]").getBaseCharge();
        assertEquals(massKey, libraryKey("PEPTIDEKc[-12.3456]"));
        assertEquals(massKey, libraryKey("PEPTIDEK_[-12.3456]"));
        assertEquals(pin("n[123.4567]PEPTIDEK").getBaseCharge(), libraryKey("n[+123.4567]PEPTIDEK"));
        assertEquals(pin("n[123.4567]PEPTIDEK").getBaseCharge(), libraryKey("[123.4567]PEPTIDEK"));
    }

    // a library's C-term mod is not its last residue's: PEPTIDEKc[-12.3456] is not PEPTIDEK, and PEPTIDEKc(UniMod:2)
    // is not read as residues
    @Test
    void aCtermModIsNotTakenForResidues() {
        assertFalse(libraryKey("PEPTIDEKc[-12.3456]").equals(pin("PEPTIDEK").getBaseCharge()));
        assertEquals("PEPTIDEK[-0.9840]|2", libraryKey("PEPTIDEKc(UniMod:2)"));
        assertEquals("PEPTIDEK[-12.3456]|2", libraryKey("PEPTIDEKc[-12.3456]"));
    }

    @Test
    void aSignedResidueMassKeysAsThePinsUnsignedOne() {
        assertEquals(pin("PEPTIDEK[114.0429]").getBaseCharge(), libraryKey("PEPTIDEK[+114.0429]"));
        assertEquals(pin("PEPM[15.9949]TIDEK").getBaseCharge(), libraryKey("PEPM[+15.9949]TIDEK"));
        assertEquals(pin("PEPM[15.9949]TIDEK").getBaseCharge(), libraryKey("PEPM[15.9949]TIDEK"));
        assertEquals(pin("PEPC[280.1899]TIDEK").getBaseCharge(), libraryKey("PEPC[+280.1899]TIDEK"));
        //a sign makes a whole number a mass, not a UniMod code
        assertEquals(pin("PEPM[16.0000]TIDEK").getBaseCharge(), libraryKey("PEPM[+16]TIDEK"));
    }

    // a pin drops its [0.0000], so a library's zero mass is no mod either
    @Test
    void aZeroMassKeysAsNoMod() {
        String pinKey = pin("n[0.0000]PEPTIDEKc[0.0000]").getBaseCharge();
        assertEquals(pin("PEPTIDEK").getBaseCharge(), pinKey);
        assertEquals(pinKey, libraryKey("n[+0.0000]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("PEPTIDEKc[+0.0000]"));
        assertEquals(pinKey, libraryKey("PEPTIDEKc[-0.0000]"));
        assertEquals(pinKey, libraryKey("_[+0.0000]PEPTIDEK"));
        assertEquals(pinKey, libraryKey("PEPTIDEK_[+0.0000]"));
        assertEquals(pinKey, libraryKey("PEPTIDEK_[-0.0000]"));
    }

    // MSFragger writes a mass just below zero as [-0.0000]. It is no mod either, as the [+0.0000] FragCast writes
    // of it is not, so the pin's peptide, the peptide FragCast is sent and the key of the library it writes agree
    @Test
    void aNegativeZeroMassIsNoMod() {
        String pinKey = pin("PEPTIDEK").getBaseCharge();
        for (String peptide : new String[] {"PEPT[-0.0000]IDEK", "n[-0.0000]PEPTIDEK", "PEPTIDEKc[-0.0000]",
                "n[-0.0000]PEPT[-0.0000]IDEKc[-0.0000]"}) {
            for (PeptideFormatter pf : new PeptideFormatter[] {pin(peptide), peptideList(peptide)}) {
                assertEquals("PEPTIDEK", pf.getBase(), peptide);
                assertEquals(pinKey, pf.getBaseCharge(), peptide);
                assertEquals("PEPTIDEK", pf.getLibraryInput(), peptide);
                assertEquals("PEPTIDEK", pf.getLibrarytsv(), peptide);
            }
        }
        //FragCast writes what it is sent, and a zero mass, of either sign, as +0.0000
        for (String library : new String[] {"PEPTIDEK", "PEPT[+0.0000]IDEK", "n[+0.0000]PEPTIDEK",
                "PEPTIDEKc[+0.0000]", "_[+0.0000]PEPTIDEK", "PEPTIDEK_[+0.0000]", "PEPT[-0.0000]IDEK"}) {
            assertEquals(pinKey, libraryKey(library), library);
        }
    }

    // beside another mod, a [-0.0000] is dropped as a [0.0000] is: a c[-0.0000] leaves no C-term mod
    @Test
    void aNegativeZeroMassIsDroppedAsAnUnsignedOneIs() {
        for (String[] signedAndUnsigned : new String[][] {
                {"n[42.0106]PEPTIDEKc[-0.0000]", "n[42.0106]PEPTIDEKc[0.0000]"},
                {"PEPTIDEM[15.9949]c[-0.0000]", "PEPTIDEM[15.9949]c[0.0000]"},
                {"n[-0.0000]PEPM[15.9949]TIDEK", "n[0.0000]PEPM[15.9949]TIDEK"},
                {"PEPTIDEK[114.0429]c[-0.0000]", "PEPTIDEK[114.0429]c[0.0000]"},
                {"n[42.0106]PEPT[-0.0000]IDEKc[-0.9840]", "n[42.0106]PEPT[0.0000]IDEKc[-0.9840]"}}) {
            String signed = signedAndUnsigned[0];
            PeptideFormatter.foundUnimods.clear();
            PeptideFormatter a = pin(signed);
            PeptideFormatter.foundUnimods.clear();
            PeptideFormatter b = pin(signedAndUnsigned[1]);
            assertEquals(b.getBaseCharge(), a.getBaseCharge(), signed);
            assertEquals(b.getLibraryInput(), a.getLibraryInput(), signed);
            assertEquals(b.cterm, a.cterm, signed);
            PeptideFormatter.foundUnimods.clear();
            String librarytsv = a.getLibrarytsv();
            PeptideFormatter.foundUnimods.clear();
            assertEquals(b.getLibrarytsv(), librarytsv, signed);
            assertEquals(a.getBaseCharge(), libraryKey(librarytsv), signed);
            assertEquals(a.getBaseCharge(), libraryKey(a.getLibraryInput()), signed);
        }
        assertEquals("n(UniMod:1)PEPTIDEK", pin("n[42.0106]PEPTIDEKc[-0.0000]").getLibrarytsv());
        assertEquals("PEPTIDEM(UniMod:35)", pin("PEPTIDEM[15.9949]c[-0.0000]").getLibrarytsv());
        assertEquals("n[42.0106]PEPTIDEKc[-0.9840]", pin("n[42.0106]PEPT[-0.0000]IDEKc[-0.9840]").getLibraryInput());
    }

    @Test
    void bothTerminalModsAndAModOfATerminalResidueKeyAsThePinDoes() {
        String bothKey = pin("n[42.0106]PEPTIDEKc[-0.9840]").getBaseCharge();
        assertEquals(bothKey, libraryKey("n(UniMod:1)PEPTIDEKc(UniMod:2)"));
        assertEquals(bothKey, libraryKey("n[+42.0106]PEPTIDEKc[-0.9840]"));
        assertEquals(bothKey, libraryKey("_(UniMod:1)PEPTIDEK_(UniMod:2)"));
        assertEquals(bothKey, libraryKey("_[+42.0106]PEPTIDEK_[-0.9840]"));
        String allKey = pin("n[42.0106]PEPM[15.9949]TIDEK[114.0429]c[-0.9840]").getBaseCharge();
        assertEquals(allKey, libraryKey("n(UniMod:1)PEPM(UniMod:35)TIDEK(UniMod:121)c(UniMod:2)"));
        assertEquals(allKey, libraryKey("_(UniMod:1)PEPM(UniMod:35)TIDEK(UniMod:121)_(UniMod:2)"));
        assertEquals(allKey, libraryKey(".(UniMod:1)PEPM(UniMod:35)TIDEK(UniMod:121).(UniMod:2)"));
        assertEquals(pin("PEPTIDEK[114.0429]c[-0.9840]").getBaseCharge(),
                libraryKey("PEPTIDEK(UniMod:121)c(UniMod:2)"));
        assertEquals(pin("n[42.0106]M[15.9949]PEPTIDEK").getBaseCharge(),
                libraryKey("n(UniMod:1)M(UniMod:35)PEPTIDEK"));
    }

    // the library FragCast writes from what it is sent keeps the pin's own n and c, so it keys as the pin does
    @Test
    void theLibraryInputKeysAsThePinDoes() {
        for (String peptide : new String[] {"n[42.0106]PEPTIDEK", "PEPTIDEKc[-0.9840]", "n[42.0106]PEPTIDEKc[-0.9840]",
                "PEPTIDEK[114.0429]c[-0.9840]", "n[42.0106]M[15.9949]PEPTIDEK", "PEPTIDEKc[0.0000]",
                "n[0.0000]PEPTIDEK", "PEPTIDEM[15.9949]c[0.0000]"}) {
            for (PeptideFormatter pf : new PeptideFormatter[] {pin(peptide), peptideList(peptide)}) {
                assertEquals(pf.getBaseCharge(), libraryKey(pf.getLibraryInput()), peptide);
            }
        }
    }

    // --- the modified column the prediction server is sent, and writes back as the library's -----

    @Test
    void theServerIsSentTerminalModsAfterTheirMarkers() {
        assertEquals("n(UniMod:1)PEPTIDEK", pin("n[42.0106]PEPTIDEK").getLibrarytsv());
        assertEquals("PEPTIDEKc(UniMod:2)", pin("PEPTIDEKc[-0.9840]").getLibrarytsv());
        assertEquals("n(UniMod:1)PEPTIDEKc(UniMod:2)", pin("n[42.0106]PEPTIDEKc[-0.9840]").getLibrarytsv());
        assertEquals("n(UniMod:1)PEPTIDEKc(UniMod:2)",
                peptideList("n[42.0106]PEPTIDEKc[-0.9840]").getLibrarytsv());
        assertEquals("PEPTIDEK(UniMod:121)c(UniMod:2)", pin("PEPTIDEK[114.0429]c[-0.9840]").getLibrarytsv());
        assertEquals("n(UniMod:1)M(UniMod:35)PEPTIDEK", pin("n[42.0106]M[15.9949]PEPTIDEK").getLibrarytsv());
        assertEquals("PEPM(UniMod:35)TIDEK", pin("PEPM[15.9949]TIDEK").getLibrarytsv());
        assertEquals("PEPTIDEK", pin("PEPTIDEK").getLibrarytsv());
    }

    // a c[0.0000] leaves no C-term mod, so the last mod is written where the pin has it
    @Test
    void theServerIsSentNoCtermModForAZeroOne() {
        assertEquals("n(UniMod:1)PEPTIDEK", pin("n[42.0106]PEPTIDEKc[0.0000]").getLibrarytsv());
        assertEquals("PEPTIDEM(UniMod:35)", pin("PEPTIDEM[15.9949]c[0.0000]").getLibrarytsv());
        assertEquals("PEPTIDEM(UniMod:35)", peptideList("PEPTIDEM[15.9949]c[0.0000]").getLibrarytsv());
        assertEquals("PEPTIDEK", pin("PEPTIDEKc[0.0000]").getLibrarytsv());
        assertEquals("PEPM(UniMod:35)TIDEK", pin("n[0.0000]PEPM[15.9949]TIDEK").getLibrarytsv());
    }

    @Test
    void aMassIsSignedToFourDecimals() {
        assertEquals("+308.1161", PTMhandler.signedMass(308.1161));
        assertEquals("+42.0106", PTMhandler.signedMass(42.010567));
        assertEquals("-0.9840", PTMhandler.signedMass(-0.984016));
        assertEquals("+0.0000", PTMhandler.signedMass(0.0));
        assertEquals("+0.0000", PTMhandler.signedMass(-0.0));
        assertEquals("+0.0000", PTMhandler.signedMass(-0.00001));
    }

    // a mod of the additional mods file without a UniMod code is sent as its mass, signed and to 4 decimals in
    // [], while the codes stay in ()
    @Test
    void theServerIsSentACustomModAsASignedMass() {
        Map<String, Double> original = PTMhandler.AAunimodToModMassAll;
        Set<String> originalKeys = PTMhandler.AAunimodToModMassAllKeys;
        Map<String, Double> withCustom = new HashMap<>(original);
        withCustom.put("Kcustom", 308.1161);
        withCustom.put("[customnterm", 123.4567);
        withCustom.put("[customcterm", -12.3456);
        PTMhandler.AAunimodToModMassAll = withCustom;
        PTMhandler.AAunimodToModMassAllKeys = withCustom.keySet();
        try {
            String[][] pinAndServer = {
                    {"PEPTIDEK[308.1161]", "PEPTIDEK[+308.1161]"},
                    {"n[123.4567]PEPTIDEK", "n[+123.4567]PEPTIDEK"},
                    {"PEPTIDEKc[-12.3456]", "PEPTIDEKc[-12.3456]"},
                    {"n[123.4567]PEPM[15.9949]TIDEK[308.1161]c[-12.3456]",
                            "n[+123.4567]PEPM(UniMod:35)TIDEK[+308.1161]c[-12.3456]"},
                    {"n[42.0106]PEPTIDEK[308.1161]c[-0.9840]", "n(UniMod:1)PEPTIDEK[+308.1161]c(UniMod:2)"}};
            for (String[] pair : pinAndServer) {
                PeptideFormatter.foundUnimods.clear();
                PeptideFormatter pf = pin(pair[0]);
                assertEquals(pair[1], pf.getLibrarytsv(), pair[0]);
                //and the library the server writes back with it keys as the pin does
                assertEquals(pf.getBaseCharge(), libraryKey(pf.getLibrarytsv()), pair[0]);
            }
        } finally {
            PTMhandler.AAunimodToModMassAll = original;
            PTMhandler.AAunimodToModMassAllKeys = originalKeys;
            PeptideFormatter.foundUnimods.clear();
        }
    }

    // what the server writes back is what it was sent, so the library it returns keys as the pin does
    @Test
    void theServersLibraryKeysAsThePinDoes() {
        for (String peptide : new String[] {"n[42.0106]PEPTIDEK", "PEPTIDEKc[-0.9840]",
                "n[42.0106]PEPTIDEKc[-0.9840]", "PEPTIDEK[114.0429]c[-0.9840]", "PEPM[15.9949]TIDEK",
                "n[42.0106]M[15.9949]PEPTIDEK", "n[42.0106]PEPTIDEKc[0.0000]", "PEPTIDEM[15.9949]c[0.0000]",
                "PEPTIDEK[114.0429]c[0.0000]"}) {
            PeptideFormatter pf = pin(peptide);
            assertEquals(pf.getBaseCharge(), libraryKey(pf.getLibrarytsv()), peptide);
        }
    }

    // DIA-NN's peptides take the same mods, in its own notation, which is as it was: no marker at either terminus
    @Test
    void theDiannPeptideIsAsItWas() {
        assertEquals("[UniMod:1]PEPM[UniMod:35]TIDEK", pin("n[42.0106]PEPM[15.9949]TIDEK").getDiann());
        assertEquals("PEPTIDEK[UniMod:121]", pin("PEPTIDEK[114.0429]").getDiann());
        assertEquals("[UniMod:1]PEPTIDEK", pin("n[42.0106]PEPTIDEK").getDiann());
    }

    // --- the peptides the rescoring models are sent ----------------------------------------------

    // a c[0.0000] or c[-0.0000] leaves no C-term mod, so the last residue's own mod is not read as one: every model
    // is sent it on the residue, as the library is
    @Test
    void aZeroCtermMassLeavesTheLastResiduesModOnIt() {
        KoinaModelSpec prosit = KoinaModelRegistry.require("Prosit_2020_intensity_HCD");
        for (String peptide : new String[] {"PEPTIDEM[15.9949]c[0.0000]", "PEPTIDEM[15.9949]c[-0.0000]"}) {
            for (PeptideFormatter pf : new PeptideFormatter[] {pin(peptide), peptideList(peptide)}) {
                assertFalse(pf.cterm, peptide);
                assertEquals("PEPTIDEM[UniMod:35]", pf.getDiann(), peptide);
                assertEquals("PEPTIDEM[UNIMOD:35]", pf.getModel(prosit), peptide);
                assertEquals("Oxidation@M", pf.getAlphapeptdeepMods(), peptide);
                assertEquals("8;", pf.getModPositions(), peptide);
            }
        }
        //a C-term mass left is a C-term mod
        assertTrue(pin("PEPTIDEKc[-0.9840]").cterm);
        assertTrue(pin("PEPTIDEM[15.9949]c[-0.9840]").cterm);
        assertEquals("PEPTIDEM[UniMod:35]", pin("PEPTIDEM[15.9949]c[-0.9840]").getDiann());
    }

    // spectraRT_full.tsv, which createFull writes with a "cterm" after a peptide whose last mod is a C-term mod, is
    // read back to move each model's predictions onto the PSMs. It reads a peptide as the requests did, so the
    // peptide it looks a prediction up under is one the model was sent
    @Test
    void theFullTsvReadsAZeroCtermMassAsTheRequestsDo(@TempDir Path tmp) throws Exception {
        String model = "Prosit_2020_intensity_HCD";
        KoinaModelSpec spec = KoinaModelRegistry.require(model);
        List<Psm> psms = List.of(new Psm("K.PEPTIDEM[15.9949]c[0.0000].R", 2),
                new Psm("K.PEPTIDEM[15.9949]c[-0.0000].R", 3), new Psm("K.n[42.0106]PEPTIDEM[15.9949]c[-0.0000].R", 2),
                new Psm("K.PEPTIDEM[15.9949]c[-0.9840].R", 2), new Psm("K.PEPTIDEM[15.9949].R", 4));
        Path pinFile = KoinaGolden.writePin(psms, tmp.resolve("zero.pin"));
        KoinaGolden.Settings settings = KoinaGolden.Settings.apply(Case.of(model, "LUMOS", "HCD", "27", psms));
        try {
            Set<String> full = new LinkedHashSet<>();
            Set<String> diann = new LinkedHashSet<>();
            Set<String> koina = new LinkedHashSet<>();
            PinReader reader = new PinReader(pinFile.toString());
            try {
                reader.createFull(full);
                reader.reset();
                reader.createDiannList(diann);
                reader.reset();
                reader.createJSON(koina, new KoinaPreCheck(spec));
            } finally {
                reader.close();
            }
            assertEquals(Set.of("PEPTIDEM[15.9949]\t2", "PEPTIDEM[15.9949]\t3", "[42.0106]PEPTIDEM[15.9949]\t2",
                    "PEPTIDEM[15.9949][-0.9840]cterm\t2", "PEPTIDEM[15.9949]\t4"), full);
            assertTrue(diann.contains("PEPTIDEM[UniMod:35]\t3"), diann.toString());
            Set<String> sentToKoina = new HashSet<>();
            for (String hit : koina) {
                String[] fields = hit.split(",");
                sentToKoina.add(fields[0] + "," + fields[1]);
            }
            assertTrue(sentToKoina.contains("PEPTIDEM[UNIMOD:35],3"), sentToKoina.toString());
            for (String line : full) {
                String[] fields = line.split("\t");
                //DiannSpeclibReader
                String diannPeptide = new PeptideFormatter(fields[0], fields[1], "base").getDiann();
                assertTrue(diann.contains(diannPeptide + "\t" + fields[1]), line + " looked up as " + diannPeptide);
                //PredictionEntryHashMap.transferKoinaPreds
                String koinaPeptide = new PeptideFormatter(fields[0], fields[1], "base").getModel(spec);
                assertTrue(sentToKoina.contains(koinaPeptide + "," + fields[1]),
                        line + " looked up as " + koinaPeptide);
            }
        } finally {
            settings.restore();
        }
    }
}
