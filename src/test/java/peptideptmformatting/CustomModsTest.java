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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HexFormat;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;

/**
 * The custom-modification syntax every FragPipe tool shares, checked against the conformance table: a
 * byte-identical copy of FragCast's {@code src/testdata/custom_mods_conformance.tsv}.
 */
public class CustomModsTest {

    /**
     * The table's SHA-256 with CRLF read as LF, the hash FragCast, FPOP-Reporter, the prediction server and
     * FragPipe check too: a table changed in one repo fails there until the change reaches the other four.
     */
    private static final String CONFORMANCE_SHA256 =
            "f04a5e83144c0ef38820d2f9d086504113a6a468db7496a59861b2290e2ced96";

    private static String conformance() throws IOException {
        try (InputStream in = CustomModsTest.class.getResourceAsStream("/custom_mods_conformance.tsv")) {
            assertNotNull(in, "custom_mods_conformance.tsv is missing from the test resources");
            return new String(in.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n");
        }
    }

    // MSBooster passes compositions on unread, so it runs the rows every reader shares and leaves the
    // composition ones to FragCast, FPOP-Reporter and the prediction server.
    @Test
    public void customModsFollowTheConformanceTable() throws IOException {
        int rows = 0;
        boolean header = true;
        for (String line : conformance().split("\n")) {
            if (line.startsWith("#")) {
                continue;
            }
            if (header) {
                header = false;
                continue;
            }
            String[] f = line.split("\t", -1);
            assertEquals(3, f.length, "not a row of scope, input and expected: " + line);
            assertTrue(f[0].equals("all") || f[0].equals("composition"), "unknown scope: " + line);
            if (!f[0].equals("all")) {
                continue;
            }
            String got;
            try {
                got = CustomMods.expand(f[1]).stream().map(CustomMods.Entry::toString)
                        .collect(Collectors.joining(";"));
            } catch (IllegalArgumentException e) {
                got = "error: " + e.getMessage();
            }
            assertEquals(f[2], got, "input: " + f[1]);
            rows++;
        }
        assertTrue(rows >= 40, "only " + rows + " rows read");
    }

    @Test
    public void theConformanceTableIsTheOneEveryReaderCopies() throws IOException, NoSuchAlgorithmException {
        byte[] digest = MessageDigest.getInstance("SHA-256").digest(conformance().getBytes(StandardCharsets.UTF_8));
        assertEquals(CONFORMANCE_SHA256, HexFormat.of().formatHex(digest),
                "custom_mods_conformance.tsv changed: it is a copy of FragCast's; change FragCast's, copy it to "
                        + "MSBooster, FPOP-Reporter, FragPipe_transfer_learn and FragPipe, and update the hash in all "
                        + "five repos");
    }
}
