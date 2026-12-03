package citations;

import allconstants.Constants;
import koinaclasses.KoinaModelRegistry;
import utils.Model;
import utils.Print;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.List;

//the Koina paper, cited when a model of the run is a Koina model
public final class KoinaCitation {
    static final String STARTER = "If using models from Koina, please cite the following:";
    static final String KOINA = "Lautenbacher L, Yang KL, Kockmann T, et al. " +
            "Koina: Democratizing machine learning for proteomics research. " +
            "Nat Commun 16, 9933 (2025). doi:10.1038/s41467-025-64870-5";
    static final String COMMENT = "#CITATIONS: ";

    private KoinaCitation() {
    }

    //prints the Koina citation and appends it to the parameter file if one of the run's final models is a Koina
    //model; a run whose models are all local (DIA-NN, FragCast) cites nothing
    public static void writeCitation(List<Model> models) throws IOException {
        boolean usesKoina = false;
        for (Model model : models) {
            if (KoinaModelRegistry.find(model.name) != null) {
                usesKoina = true;
                break;
            }
        }
        if (!usesKoina) {
            return;
        }

        Print.printInfo(STARTER);
        Print.printInfo(KOINA);
        Files.write(Paths.get(Constants.paramsList), List.of(COMMENT + STARTER, COMMENT + KOINA),
                StandardOpenOption.APPEND);
    }
}
