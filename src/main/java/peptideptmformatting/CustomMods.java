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

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/**
 * FragPipe's custom-modification syntax: {@code ;}-separated entries, each
 * {@code name@sites,composition,loss_composition,mass}. Every FragPipe tool that reads custom modifications
 * reads it the same way - FragCast, whose {@code featurize::parse_custom_mods} is the reference, FPOP-Reporter,
 * the prediction server and FragPipe - and {@code custom_mods_conformance.tsv} in the test resources, a copy of
 * FragCast's, holds the cases they all must agree on. The rules:
 * <ul>
 *   <li>An entry has 4 comma-separated fields; a trailing comma is ignored, a fifth field with something in it
 *   is not.</li>
 *   <li>The sites are what follows the last {@code @}: residue letters, {@code n} and {@code c} for the
 *   peptide termini, and {@code *} for the 20 residues of {@link #WILDCARD_SITES}. Each character is a site,
 *   and one listed twice counts once. The name before the {@code @} must not be empty.</li>
 *   <li>The mass is a decimal number, optionally signed and with an exponent.</li>
 *   <li>A {@code name@site} defined twice must be defined the same way: composition, loss and mass the same
 *   text once trimmed. A mod written twice counts once.</li>
 * </ul>
 * MSBooster passes a composition on unread, so it makes every check but the composition's; FragCast and the
 * prediction server read the composition. The messages are FragCast's, word for word.
 */
public final class CustomMods {

    /** The residues a site of {@code *} stands for, in the order a wildcard expands to. */
    public static final String WILDCARD_SITES = "ACDEFGHIKLMNPQRSTVWY";

    /** A mass as every reader of the syntax takes it: no {@code NaN}, {@code Infinity}, hex or suffix. */
    private static final Pattern MASS = Pattern.compile("[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?");

    private CustomMods() {
    }

    /**
     * One modification on one site, as an entry with several sites stands for one per site.
     *
     * @param name        the name, without the {@code @}
     * @param site        a residue letter, or {@code n} or {@code c} for a peptide terminus
     * @param composition the composition as written, trimmed
     * @param loss        the loss composition as written, trimmed, empty when there is none
     * @param mass        the mass as written, trimmed
     */
    public record Entry(String name, char site, String composition, String loss, String mass) {

        /** {@code name@site}, as the additional modifications file and the prediction server name it. */
        public String nameAtSite() {
            return name + "@" + site;
        }

        /** The entry as the syntax writes it, {@code name@site,composition,loss,mass}. */
        @Override
        public String toString() {
            return nameAtSite() + "," + composition + "," + loss + "," + mass;
        }
    }

    /**
     * The modifications {@code mods} stands for, one per {@code name@site}, in the order written; a
     * {@code name@site} defined twice the same way is given once.
     *
     * @throws IllegalArgumentException with FragCast's message, naming the entry, when an entry breaks a rule
     */
    public static List<Entry> expand(String mods) {
        List<Entry> out = new ArrayList<>();
        if (mods == null) {
            return out;
        }
        Map<String, String[]> defined = new HashMap<>(); //name@site -> {values, the entry that defined it}
        for (String raw : mods.split(";", -1)) {
            String entry = raw.strip();
            if (entry.isEmpty()) {
                continue;
            }
            String[] f = entry.split(",", -1);
            boolean extra = false;
            for (int i = 4; i < f.length; i++) {
                extra |= !f[i].strip().isEmpty();
            }
            if (f.length < 4 || extra) {
                throw new IllegalArgumentException("custom mod '" + entry + "' must have 4 comma-separated fields, "
                        + "name@site,composition,loss_composition,mass (the loss composition may be blank, and a "
                        + "trailing comma is ignored)");
            }
            String label = f[0].strip();
            int at = label.lastIndexOf('@');
            if (at < 0) {
                throw new IllegalArgumentException("custom mod '" + label
                        + "' has no '@' between its name and its site, as in MyMod@STY");
            }
            String name = label.substring(0, at).strip();
            if (name.isEmpty()) {
                throw new IllegalArgumentException("custom mod '" + label + "' has no name before its '@'");
            }
            String site = label.substring(at + 1).strip();
            if (site.isEmpty()) {
                throw new IllegalArgumentException("custom mod '" + label + "' has no site after its '@'");
            }
            String sites = sites(site);
            if (sites == null) {
                throw new IllegalArgumentException("custom mod '" + label + "': site '" + site
                        + "' may hold only the residue letters " + WILDCARD_SITES + ", n for the peptide N-terminus, "
                        + "c for the C-terminus and * for all 20 residues");
            }
            String composition = f[1].strip();
            String loss = f[2].strip();
            String mass = f[3].strip();
            if (!isMass(mass)) {
                throw new IllegalArgumentException("custom mod '" + label + "': bad mass '" + mass + "'");
            }
            String values = composition + "," + loss + "," + mass; //no field holds a comma
            List<Entry> these = new ArrayList<>();
            for (char s : sites.toCharArray()) {
                String key = name + "@" + s;
                String[] before = defined.get(key);
                if (before == null) {
                    defined.put(key, new String[]{values, entry});
                    these.add(new Entry(name, s, composition, loss, mass));
                } else if (!before[0].equals(values)) {
                    throw new IllegalArgumentException("custom mod '" + key
                            + "' is defined twice with different values: '" + before[1] + "' and '" + entry + "'");
                }
            }
            out.addAll(these);
        }
        return out;
    }

    /**
     * The sites {@code site} stands for, one character each, {@code *} expanded to {@link #WILDCARD_SITES} and
     * a site listed twice once, in the order written; null when a character is none of these.
     */
    static String sites(String site) {
        StringBuilder sites = new StringBuilder();
        for (char c : site.toCharArray()) {
            String these;
            if (c == '*') {
                these = WILDCARD_SITES;
            } else if (c == 'n' || c == 'c' || WILDCARD_SITES.indexOf(c) >= 0) {
                these = String.valueOf(c);
            } else {
                return null;
            }
            for (char s : these.toCharArray()) {
                if (sites.indexOf(String.valueOf(s)) < 0) {
                    sites.append(s);
                }
            }
        }
        return sites.toString();
    }

    /** Whether {@code text} is a mass every reader takes: a finite decimal number. */
    static boolean isMass(String text) {
        return MASS.matcher(text).matches() && Double.isFinite(Double.parseDouble(text));
    }
}
