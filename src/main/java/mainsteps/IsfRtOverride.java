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

package mainsteps;

import predictions.PredictionEntry;
import predictions.PredictionEntryHashMap;
import readers.datareaders.IsfAnnotation;

/**
 * Finds the prediction whose RT a PSM that MSFragger marked as an in-source fragment (ISF) is
 * scored against. Stateless, so thread safe: PSMs of a pin are matched in parallel.
 *
 * <p>An ISF ion is made in the source from a co-eluting parent ion, so it elutes with the parent.
 * Its expected RT is the parent's prediction, which exists because the parent is itself a pin row.
 * When it does not, or is 0 (no RT predicted), the PSM keeps its own prediction. In a mass-offset
 * search the parent's key also picks the RT calibration curve: its prediction lives on the parent's
 * offset group curve, not on the one of the ISF's own name.
 */
public final class IsfRtOverride {

    /**
     * The parent prediction an ISF PSM is scored against, or null when it is missing or has no RT
     * (the PSM then keeps its own).
     */
    public PredictionEntry parentPrediction(IsfAnnotation isf, PredictionEntryHashMap allPreds) {
        PredictionEntry parent = allPreds.get(isf.parentBaseCharge);
        if (parent == null || parent.RT == 0f) {
            return null;
        }
        return parent;
    }
}
