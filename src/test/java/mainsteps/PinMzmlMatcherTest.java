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

import java.io.File;
import java.util.Map;
import java.util.TreeMap;
import org.junit.jupiter.api.Test;

/**
 * The run names a spectrum file given by its path is filed under, which pin files are matched to.
 */
class PinMzmlMatcherTest {

    private static Map<String, File> filed(String path) {
        Map<String, File> map = new TreeMap<>();
        PinMzmlMatcher.addSpectrumFile(map, new File(path));
        return map;
    }

    @Test
    void aSpectrumFileIsFiledUnderItsName() {
        assertEquals(Map.of("run", new File("dir/run.mzML")), filed("dir/run.mzML"));
        assertEquals(Map.of("run", new File("dir/run.mgf")), filed("dir/run.mgf"));
    }

    @Test
    void anUncalibratedFileIsAlsoFiledUnderItsRun() {
        File mzml = new File("dir/run_uncalibrated.mzML");
        assertEquals(Map.of("run", mzml, "run_uncalibrated", mzml), filed(mzml.getPath()));
        File mgf = new File("dir/run_uncalibrated.mgf");
        assertEquals(Map.of("run", mgf), filed(mgf.getPath()));
    }

    /**
     * A path shorter than the suffixes compared with it, such as a file in the working directory.
     */
    @Test
    void aShortPathIsFiledUnderItsName() {
        assertEquals(Map.of("a", new File("a.mzML")), filed("a.mzML"));
        assertEquals(Map.of("a", new File("a.mgf")), filed("a.mgf"));
        assertEquals(Map.of("", new File(".mgf")), filed(".mgf"));
        assertEquals(Map.of("uncalibrated", new File("uncalibrated.mzML")), filed("uncalibrated.mzML"));
    }

    @Test
    void anyOtherFileIsLeftOut() {
        assertEquals(Map.of(), filed("a.raw"));
        assertEquals(Map.of(), filed("mgf"));
        assertEquals(Map.of(), filed("run.mzXML"));
    }
}
