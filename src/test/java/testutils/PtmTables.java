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

package testutils;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import allconstants.Constants;
import peptideptmformatting.PTMhandler;

/**
 * Puts back the modification tables {@link PTMhandler} keeps for the whole JVM, and the
 * {@link Constants#additionalModsFile} they are read from, as they were when it was taken.
 *
 * <p>A {@code --custom-mods} flag writes that file and rebuilds the tables from it, so a test that
 * passes one would otherwise leave its modifications in every table a later test formats peptides
 * with. Two of them are added to rather than rebuilt - the AlphaPeptDeep names - so they are copied,
 * where the others need only their references kept.
 */
public final class PtmTables implements AutoCloseable {
    private final String additionalModsFile = Constants.additionalModsFile;
    private final Map<Integer, Double> unimodToModMassAll = PTMhandler.unimodToModMassAll;
    private final Map<String, Double> aaUnimodToModMassAll = PTMhandler.AAunimodToModMassAll;
    private final Set<String> aaUnimodToModMassAllKeys = PTMhandler.AAunimodToModMassAllKeys;
    private final TreeMap<Double, HashSet<String>> aamassToAlphapeptdeep = PTMhandler.aamassToAlphapeptdeep;
    private final Set<String> alphapeptdeepModNames = new HashSet<>(PTMhandler.alphapeptdeepModNames);
    private final Map<String, String> writeOutAlphapeptdeepModNames =
            new HashMap<>(PTMhandler.writeOutAlphapeptdeepModNames);

    private PtmTables() {}

    /** Remember the tables as they are now. */
    public static PtmTables take() {
        return new PtmTables();
    }

    @Override
    public void close() {
        Constants.additionalModsFile = additionalModsFile;
        PTMhandler.unimodToModMassAll = unimodToModMassAll;
        PTMhandler.AAunimodToModMassAll = aaUnimodToModMassAll;
        PTMhandler.AAunimodToModMassAllKeys = aaUnimodToModMassAllKeys;
        PTMhandler.aamassToAlphapeptdeep = aamassToAlphapeptdeep;
        PTMhandler.alphapeptdeepModNames.retainAll(alphapeptdeepModNames);
        PTMhandler.alphapeptdeepModNames.addAll(alphapeptdeepModNames);
        PTMhandler.writeOutAlphapeptdeepModNames.clear();
        PTMhandler.writeOutAlphapeptdeepModNames.putAll(writeOutAlphapeptdeepModNames);
    }
}
