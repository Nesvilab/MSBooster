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

import static org.junit.jupiter.api.Assertions.assertEquals;

import org.junit.jupiter.api.Test;

/** The one line each rescored pin gets, which is also the run's progress. */
class PercolatorFormatterTest {

    @Test
    void aRescoredPinSaysWhichOfHowManyItIsAndItsPsms() {
        assertEquals("Rescored run1.pin (2 of 3): 1234 PSMs",
                PercolatorFormatter.rescoredLine("run1.pin", 2, 3, 1234));
    }

    @Test
    void oneOrNoPsmIsCountedInGoodEnglish() {
        assertEquals("Rescored run.pin (1 of 1): 1 PSM", PercolatorFormatter.rescoredLine("run.pin", 1, 1, 1));
        assertEquals("Rescored empty.pin (1 of 2): 0 PSMs", PercolatorFormatter.rescoredLine("empty.pin", 1, 2, 0));
    }
}
