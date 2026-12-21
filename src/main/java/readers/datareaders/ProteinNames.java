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

package readers.datareaders;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * The protein and gene names a predicted library is written with ({@code ProteinId}, {@code GeneName},
 * {@code AllMappedProteins}, {@code AllMappedGenes}), read from FASTA headers by the rule of
 * {@link ProteinHeaderParser} - the one FragCast's {@code build-library} names its library by
 * ({@code src/protein_names.rs}).
 *
 * <p>A protein label is a FASTA header's first word ({@code sp|P02768|ALBU_HUMAN}). With a FASTA it is
 * named from its full header, which holds {@code GN=}; a decoy label the FASTA lacks is named from its
 * target's header. A label the FASTA lacks, or every label without one, is named from the label alone.
 * A decoy's Protein ID and gene carry its prefix ({@code rev_P02768}).
 */
public final class ProteinNames {
    private final String decoyPrefix;
    /** Each label's {Protein ID, gene}. */
    private final Map<String, String[]> names = new HashMap<>();

    /**
     * Names every label of {@code cells} ({@code ;}-separated protein labels), from its header in
     * {@code fasta} when it is not empty.
     */
    public ProteinNames(Collection<String> cells, String fasta, String decoyPrefix) throws IOException {
        this.decoyPrefix = decoyPrefix;
        final Set<String> labels = new HashSet<>();
        for (String cell : cells) {
            labels.addAll(labels(cell));
        }
        final Map<String, String> headers = new HashMap<>();
        if (fasta != null && !fasta.isEmpty()) {
            final Set<String> wanted = new HashSet<>();
            for (String label : labels) {
                wanted.add(ProteinHeaderParser.firstWord(label));
                wanted.add(ProteinHeaderParser.firstWord(withoutMarker(label)));
            }
            try (BufferedReader reader = Files.newBufferedReader(Paths.get(fasta), StandardCharsets.UTF_8)) {
                String line;
                while ((line = reader.readLine()) != null) {
                    if (line.startsWith(">")) {
                        final String header = line.substring(1).trim();
                        final String id = ProteinHeaderParser.firstWord(header);
                        if (wanted.contains(id)) {
                            headers.putIfAbsent(id, header);
                        }
                    }
                }
            }
        }
        for (String label : labels) {
            final String bare = withoutMarker(label);
            final String marker = label.substring(0, label.length() - bare.length());
            String header = headers.get(ProteinHeaderParser.firstWord(label));
            if (header != null) {
                header = withoutMarker(header);
            } else {
                header = headers.getOrDefault(ProteinHeaderParser.firstWord(bare), bare);
            }
            names.put(label, new String[]{
                    marker + ProteinHeaderParser.proteinId(header, decoyPrefix),
                    marker + ProteinHeaderParser.geneOrProteinId(header, decoyPrefix)});
        }
    }

    /** A label without the decoy prefix it starts with. */
    private String withoutMarker(String label) {
        return !decoyPrefix.isEmpty() && label.startsWith(decoyPrefix) ? label.substring(decoyPrefix.length()) : label;
    }

    /** The labels of a protein cell: its {@code ;}-separated entries, trimmed, empty ones left out. */
    static List<String> labels(String cell) {
        final List<String> out = new ArrayList<>();
        if (cell == null) {
            return out;
        }
        for (String label : cell.split(";")) {
            final String l = label.trim();
            if (!l.isEmpty()) {
                out.add(l);
            }
        }
        return out;
    }

    /** A label's {Protein ID, gene}. */
    private String[] name(String label) {
        final String[] known = names.get(label);
        if (known != null) {
            return known;
        }
        //every label the constructor was given is named; this serves a cell it was not given
        final String bare = withoutMarker(label);
        final String marker = label.substring(0, label.length() - bare.length());
        return new String[]{
                marker + ProteinHeaderParser.proteinId(bare, decoyPrefix),
                marker + ProteinHeaderParser.geneOrProteinId(bare, decoyPrefix)};
    }

    /**
     * The names of the entry whose protein cell is {@code cell}: {ProteinId, GeneName,
     * AllMappedProteins, AllMappedGenes}. ProteinId and GeneName are the first label's, AllMappedProteins
     * the labels, and AllMappedGenes each label's gene, repeats removed, all {@code ;}-joined.
     */
    public String[] resolve(String cell) {
        final List<String> labels = labels(cell);
        if (labels.isEmpty()) {
            return new String[]{"", "", "", ""};
        }
        final List<String> genes = new ArrayList<>();
        for (String label : labels) {
            final String gene = name(label)[1];
            if (!genes.contains(gene)) {
                genes.add(gene);
            }
        }
        final String[] first = name(labels.get(0));
        return new String[]{first[0], first[1], String.join(";", labels), String.join(";", genes)};
    }
}
