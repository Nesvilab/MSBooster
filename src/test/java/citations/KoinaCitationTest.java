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

package citations;

import static org.junit.jupiter.api.Assertions.assertEquals;

import allconstants.Constants;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import utils.Model;

class KoinaCitationTest {
    private static List<String> paramsAfter(Path dir, List<Model> models) throws Exception {
        Path params = dir.resolve("msbooster_params.txt");
        String saved = Constants.paramsList;
        try {
            Constants.paramsList = params.toString();
            Files.writeString(params, "spectraModel=" + models.get(0).name + "\n", StandardCharsets.UTF_8);
            KoinaCitation.writeCitation(models);
            return Files.readAllLines(params, StandardCharsets.UTF_8);
        } finally {
            Constants.paramsList = saved;
        }
    }

    //D6: a run with a Koina model cites Koina in the params file, and only Koina: no line for each model
    @Test
    void aRunWithAKoinaModelCitesKoinaAlone(@TempDir Path dir) throws Exception {
        List<String> lines = paramsAfter(dir, List.of(
                new Model("Prosit_2020_intensity_HCD", "spectra"),
                new Model("Chronologer_RT", "RT"),
                new Model("IM2Deep", "IM"),
                new Model("Altimeter_2024_intensities", "spectra"), //as the auxiliary spectra model
                new Model("DIA-NN", "RT")));
        assertEquals(List.of("spectraModel=Prosit_2020_intensity_HCD",
                "#CITATIONS: If using models from Koina, please cite the following:",
                "#CITATIONS: Lautenbacher L, Yang KL, Kockmann T, et al. Koina: Democratizing machine learning for "
                        + "proteomics research. Nat Commun 16, 9933 (2025). doi:10.1038/s41467-025-64870-5"),
                lines);
    }

    //one Koina model among local ones is enough, whichever slot it fills
    @Test
    void oneKoinaModelIsEnough(@TempDir Path dir) throws Exception {
        List<String> lines = paramsAfter(dir, List.of(
                new Model("DIA-NN", "spectra"),
                new Model("FragCast", "RT"),
                new Model("AlphaPept_ccs_generic", "IM")));
        assertEquals(List.of("spectraModel=DIA-NN",
                KoinaCitation.COMMENT + KoinaCitation.STARTER,
                KoinaCitation.COMMENT + KoinaCitation.KOINA), lines);
    }

    //a run whose final models are all local cites nothing, even if Koina was a candidate of its best-model search
    @Test
    void aRunWithoutAKoinaModelCitesNothing(@TempDir Path dir) throws Exception {
        assertEquals(List.of("spectraModel=DIA-NN"), paramsAfter(dir, List.of(
                new Model("DIA-NN", "spectra"),
                new Model("FragCast", "RT"),
                new Model("DIA-NN", "IM"))));
    }
}
