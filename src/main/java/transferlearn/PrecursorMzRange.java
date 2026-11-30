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

package transferlearn;

import features.spectra.MassCalculator;

import java.util.ArrayList;
import java.util.List;

import static utils.Print.printInfo;

/**
 * The {@code --min-precursor-mz} and {@code --max-precursor-mz} options of both predictors: the
 * precursor m/z range a library predicted from a peptide list is limited to, both ends included.
 * Either is optional, and an absent one is no limit on that side.
 *
 * <p>It applies where a peptide list is expanded into precursors, which both predictors do here: a
 * precursor outside the range is not written to the prediction input, whether its charge is the one
 * the list names or one of {@code --min-charge}..{@code --max-charge}. A pin-derived run takes its
 * precursors from the search, which held them to its own range, so the options are refused there.
 *
 * <p>The m/z is the peptide's as the list writes it ({@link #precursorMz}), modifications included.
 * FragCast is handed the same range ({@link #builderArgs}): its m/z comes from its own UniMod table and
 * may differ from this one in the last digits, so a precursor this side keeps at the very edge of the
 * range is still left out of the library if FragCast puts it outside. The prediction server is not
 * told: it predicts the precursors it is sent.
 */
final class PrecursorMzRange {
    static final String MIN_FLAG = "--min-precursor-mz";
    static final String MAX_FLAG = "--max-precursor-mz";
    static final String USAGE = MIN_FLAG + " <m/z> " + MAX_FLAG + " <m/z>";

    private static final double H2O = 18.0105646837;
    private static final double PROTON = 1.00727646688;

    //as given, so FragCast reads exactly the value this side did
    private String minText;
    private String maxText;
    private double min = Double.NEGATIVE_INFINITY;
    private double max = Double.POSITIVE_INFINITY;
    private long admitted;
    private long outside;

    /**
     * Take the value that follows {@link #MIN_FLAG} or {@link #MAX_FLAG}.
     *
     * @throws IllegalArgumentException when it is not a finite, non-negative m/z
     */
    void accept(String flag, String value) {
        final double mz;
        try {
            mz = Double.parseDouble(value.trim());
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(flag + " must be an m/z, got " + value);
        }
        if (!Double.isFinite(mz) || mz < 0) {
            throw new IllegalArgumentException(flag + " must be a finite, non-negative m/z, got " + value);
        }
        if (flag.equals(MIN_FLAG)) {
            min = mz;
            minText = value.trim();
        } else if (flag.equals(MAX_FLAG)) {
            max = mz;
            maxText = value.trim();
        } else {
            throw new IllegalArgumentException("not a precursor m/z flag: " + flag);
        }
    }

    /**
     * Check the range as a whole, once both flags have been read.
     *
     * @param fromPeptideList whether the precursors come from {@code --peptide-list-to-predict}
     * @throws IllegalArgumentException when the minimum is not below the maximum, or when the range is
     *                                  given for a run whose precursors come from the pin files
     */
    void check(boolean fromPeptideList) {
        if (minText != null && maxText != null && !(min < max)) {
            throw new IllegalArgumentException(MIN_FLAG + " " + minText + " is not below " + MAX_FLAG + " " +
                    maxText + ", so no precursor would be predicted");
        }
        if (isSet() && !fromPeptideList) {
            throw new IllegalArgumentException(MIN_FLAG + " and " + MAX_FLAG + " apply to the precursors of " +
                    "--peptide-list-to-predict; without it the precursors are this job's PSMs, which the " +
                    "search already held to its precursor m/z range");
        }
    }

    boolean isSet() {
        return minText != null || maxText != null;
    }

    /**
     * Whether the precursor of {@code base} at {@code charge} is inside the range, counted either way.
     *
     * @param base the peptide as {@link peptideptmformatting.PeptideFormatter#getBase} writes it:
     *             residues, each modification as its delta mass in brackets after the residue it is on,
     *             an N-terminal one before the first residue
     */
    boolean admits(String base, int charge) {
        if (!isSet()) {
            admitted++;
            return true;
        }
        final double mz = precursorMz(base, charge);
        if (mz >= min && mz <= max) {
            admitted++;
            return true;
        }
        outside++;
        return false;
    }

    /** The precursors {@link #admits} let through. */
    long admitted() {
        return admitted;
    }

    /** The precursors {@link #admits} left out. */
    long outside() {
        return outside;
    }

    /** Whether the range left out every precursor there was, so there is nothing to predict. */
    boolean leftNothing() {
        return admitted == 0 && outside > 0;
    }

    /** Say how many precursors the range left out; nothing when it left out none. */
    void report() {
        if (outside > 0) {
            printInfo("Left out " + outside + " of " + (admitted + outside) + " precursors: precursor m/z " +
                    "outside " + describe());
        }
    }

    /** The range, as the log names it. */
    String describe() {
        if (minText != null && maxText != null) {
            return minText + "-" + maxText;
        }
        return minText != null ? "at least " + minText : "at most " + maxText;
    }

    /** The flags FragCast's {@code build-library} takes for the range, as given; none when unset. */
    List<String> builderArgs() {
        final List<String> args = new ArrayList<>(4);
        if (minText != null) {
            args.add(MIN_FLAG);
            args.add(minText);
        }
        if (maxText != null) {
            args.add(MAX_FLAG);
            args.add(maxText);
        }
        return args;
    }

    /**
     * The monoisotopic m/z of {@code base} at {@code charge}: the residues
     * ({@link MassCalculator#AAmap}, which carries the masses a parameter file gives B, J, O, U and Z),
     * every bracketed delta mass, water, and a proton per charge.
     */
    static double precursorMz(String base, int charge) {
        double mass = H2O;
        for (int i = 0; i < base.length(); i++) {
            final char c = base.charAt(i);
            if (c == '[') {
                final int close = base.indexOf(']', i);
                mass += Double.parseDouble(base.substring(i + 1, close));
                i = close;
            } else {
                final Float residue = MassCalculator.AAmap.get(c);
                if (residue != null) {
                    mass += residue;
                }
            }
        }
        return (mass + charge * PROTON) / charge;
    }
}
