package clans;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import clans.io.BitscoreAndDescriptionIO;
import clans.io.ClusterDataLoadHelper;
import clans.model.ClusterData;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalHsp;

/**
 * Unit and headless integration tests for {@link BitscoreAndDescriptionIO}, {@code -infile_bitscores}, and
 * {@code -import_descriptions}.
 */
public class BitscoreAndDescriptionIOTest {

    @AfterEach
    public void resetMainState() {
        Main.resetDefaults();
    }

    @Test
    public void convertScoreToSyntheticEvalueHandlesNormalAndLargeBitscoresWithoutUnderflow() {
        assertEquals(1.0, BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(0.0, 50.0), 1e-12);
        double mid = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(20.0, 50.0);
        assertEquals(Math.pow(2.0, -20.0), mid, 1e-18);

        double largeMax = 2000.0;
        double e0 = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(0.0, largeMax);
        double eHalf = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(1000.0, largeMax);
        double eTop = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(2000.0, largeMax);
        assertEquals(e0, 1.0, 1e-12);
        assertEquals(eHalf, 1e-150, 1e-155);
        assertEquals(eTop, 1e-300, 1e-305);
        assertTrue(e0 > eHalf && eHalf > eTop && eTop > 0.0, "Synthetic E-values must stay strictly monotonic > 0");

        assertEquals(1.0, BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(-1.0, 50.0), 1e-12);
        assertEquals(1.0, BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(Double.NaN, 50.0), 1e-12);
    }

    @Test
    public void loadBitscoresGroupsDirectedHspsPreservesVerticesAndRespectsEvalCutoff(@TempDir Path tempDir)
            throws Exception {
        Path file = tempDir.resolve("hhsearch_scores.tsv");
        Files.writeString(file,
                "# id1\tid2\tscore\n"
                        + "seqA\tseqB\t40.0\n"
                        + "seqA\tseqB\t15.0\n"
                        + "seqB\tseqA\t30.0\n"
                        + "seqC\tseqD\t2.0\n"
                        + "// trailing comment\n",
                StandardCharsets.UTF_8);

        BitscoreAndDescriptionIO.BitscoreImportResult lenient = BitscoreAndDescriptionIO.loadBitscores(file.toFile(),
                10.0);
        assertFalse(lenient.usedScaledMapping);
        assertEquals(40.0, lenient.maxScore, 1e-9);
        assertEquals(4, lenient.sequences.length);
        assertArrayEquals(new String[] { "seqA", "seqB", "seqC", "seqD" }, lenient.sequenceNames);
        assertEquals(3, lenient.blasthits.length);

        MinimalHsp abHit = lenient.blasthits[0];
        assertEquals(0, abHit.query);
        assertEquals(1, abHit.hit);
        assertEquals(2, abHit.val.length);
        assertEquals(Math.pow(2.0, -40.0), abHit.val[0], 1e-18);
        assertEquals(Math.pow(2.0, -15.0), abHit.val[1], 1e-15);

        BitscoreAndDescriptionIO.BitscoreImportResult strict = BitscoreAndDescriptionIO.loadBitscores(file.toFile(),
                1e-4);
        assertEquals(4, strict.sequences.length, "All vertices must stay registered even when edges fail -eval");
        assertEquals(2, strict.blasthits.length, "(seqC, seqD) score=2 -> E=0.25 should be filtered by 1e-4");
    }

    @Test
    public void loadBitscoresRejectsNegativeOrMalformedRows(@TempDir Path tempDir) throws IOException {
        Path negative = tempDir.resolve("bad_negative.tsv");
        Files.writeString(negative, "a\tb\t-5.0\n", StandardCharsets.UTF_8);
        assertThrows(java.text.ParseException.class,
                () -> BitscoreAndDescriptionIO.loadBitscores(negative.toFile(), 10.0));

        Path shortRow = tempDir.resolve("bad_cols.tsv");
        Files.writeString(shortRow, "only_two\tcolumns\n", StandardCharsets.UTF_8);
        assertThrows(java.text.ParseException.class,
                () -> BitscoreAndDescriptionIO.loadBitscores(shortRow.toFile(), 10.0));
    }

    @Test
    public void loadAndApplyDescriptionsUpdatesHeadersWithoutDuplicatingIds(@TempDir Path tempDir) throws IOException {
        Path descFile = tempDir.resolve("descriptions.tsv");
        Files.writeString(descFile,
                "# id\tdescription\n"
                        + ">seq1\tKinase domain\tfrom human\n"
                        + "seq2\tseq2 Transcription factor\n"
                        + "seq3\tUncharacterized protein\n",
                StandardCharsets.UTF_8);

        Map<String, String> descriptions = BitscoreAndDescriptionIO.loadDescriptions(descFile.toFile());
        assertEquals(3, descriptions.size());

        String[] names = { "seq1", "seq2 old metadata", "seqX unchanged", "seq3" };
        int updated = BitscoreAndDescriptionIO.applyDescriptions(names, descriptions);
        assertEquals(3, updated);
        assertEquals("seq1 Kinase domain from human", names[0]);
        assertEquals("seq2 Transcription factor", names[1]);
        assertEquals("seqX unchanged", names[2]);
        assertEquals("seq3 Uncharacterized protein", names[3]);
    }

    @Test
    public void cliParsingHandlesBitscoreAndDescriptionOptionsAndHelpText() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-infile_bitscores", "scores.tsv",
                "-import_descriptions", "desc.tsv"
        }));
        assertEquals("scores.tsv", Main.bitscoresFilename);
        assertEquals("desc.tsv", Main.descriptionsFilename);
        assertTrue(Main.docalc);

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-bitscores", "b.tsv",
                "-descriptions", "d.tsv"
        }));
        assertEquals("b.tsv", Main.bitscoresFilename);
        assertEquals("d.tsv", Main.descriptionsFilename);

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-load", "in.clans", "-desc", "d2.tsv" }));
        assertEquals("in.clans", Main.input_filename);
        assertEquals("d2.tsv", Main.descriptionsFilename);
        assertFalse(Main.docalc);

        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-infile_bitscores" }));
        assertFalse(Main.parse_arguments(new String[] { "-import_descriptions" }));

        String help = Main.buildUsageHelpText();
        assertTrue(help.contains("-infile_bitscores"), "Help text should list -infile_bitscores");
        assertTrue(help.contains("-import_descriptions"), "Help text should list -import_descriptions");
    }

    @Test
    public void headlessBitscoreClusteringAndLoadDescriptionRoundTripWorkEndToEnd(@TempDir Path tempDir)
            throws Exception {
        Path scoresFile = tempDir.resolve("scores.tsv");
        Files.writeString(scoresFile,
                "P1\tP2\t120.0\n"
                        + "P2\tP1\t118.0\n"
                        + "P3\tP4\t1350.0\n"
                        + "P4\tP3\t1340.0\n"
                        + "P1\tP3\t12.0\n",
                StandardCharsets.UTF_8);

        Path desc1File = tempDir.resolve("desc1.tsv");
        Files.writeString(desc1File,
                "P1\tAlpha hydrolase\n"
                        + "P3\tGamma dehydrogenase\n",
                StandardCharsets.UTF_8);

        Path outClans = tempDir.resolve("bitscores_out.clans");

        Main.resetDefaults();
        Main.main(new String[] {
                "-infile_bitscores", scoresFile.toAbsolutePath().toString(),
                "-import_descriptions", desc1File.toAbsolutePath().toString(),
                "-nographics", "T",
                "-rounds", "5",
                "-saveto", outClans.toAbsolutePath().toString()
        });
        assertTrue(Files.exists(outClans), "Headless -infile_bitscores should write output .clans file");

        ClusterDataLoadHelper loaded = ClusterData.load_run_from_file(outClans.toFile());
        assertEquals(4, loaded.inaln.length);
        assertEquals(5, loaded.rounds);
        assertEquals("P1 Alpha hydrolase", loaded.inaln[0].name);
        assertEquals("P2", loaded.inaln[1].name);
        assertEquals("P3 Gamma dehydrogenase", loaded.inaln[2].name);
        assertEquals("P4", loaded.inaln[3].name);
        assertTrue(loaded.blasthits.length >= 4);

        // Verify empty stub sequences produce zeroed seqlengths (no Float.NaN from 0/0)
        ClusterData runtimeData = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
                new HashMap<String, Integer>(), 10.0, 0.1, -1f, 0, 1, false, "", "", true, "", new String[0],
                new StringBuffer(), outClans.toAbsolutePath().toString());
        runtimeData.nographics = true;
        runtimeData.injectLoadedDataIntoExisting(outClans.toAbsolutePath().toString(), loaded);
        for (float len : runtimeData.seqlengths) {
            assertFalse(Float.isNaN(len), "seqlengths must not be NaN for empty sequence stubs");
            assertEquals(0f, len, 1e-6f);
        }

        // Now attach new descriptions onto the saved .clans file via -load without changing rounds/coordinates
        Path desc2File = tempDir.resolve("desc2.tsv");
        Files.writeString(desc2File,
                "P2\tBeta cofactor\n"
                        + "P4\tDelta synthase\n",
                StandardCharsets.UTF_8);
        Path updatedClans = tempDir.resolve("bitscores_updated.clans");

        Main.resetDefaults();
        Main.main(new String[] {
                "-load", outClans.toAbsolutePath().toString(),
                "-import_descriptions", desc2File.toAbsolutePath().toString(),
                "-nographics", "T",
                "-saveto", updatedClans.toAbsolutePath().toString()
        });
        assertTrue(Files.exists(updatedClans), "Headless -load + -import_descriptions should write updated .clans");

        ClusterDataLoadHelper updated = ClusterData.load_run_from_file(updatedClans.toFile());
        assertEquals(5, updated.rounds, "Description-only import should not run extra clustering rounds");
        assertEquals("P1 Alpha hydrolase", updated.inaln[0].name);
        assertEquals("P2 Beta cofactor", updated.inaln[1].name);
        assertEquals("P3 Gamma dehydrogenase", updated.inaln[2].name);
        assertEquals("P4 Delta synthase", updated.inaln[3].name);
        for (int i = 0; i < loaded.posarr.length; i++) {
            assertArrayEquals(loaded.posarr[i], updated.posarr[i], 1e-5f,
                    "Coordinates should remain unchanged after 0-round description import");
        }
        assertEquals(loaded.blasthits.length, updated.blasthits.length);
        assertTrue(Arrays.stream(updated.blasthits).allMatch(h -> h.val.length > 0));
    }

    @Test
    public void convertScoreWithMaxAndThresholdScoresMapsLinearlyBelowThresholdAndCapsAboveMax() {
        double maxCap = 100.0;
        double threshold = 20.0;

        // At and below threshold_score: linear in [0.001 .. 0.1]
        assertEquals(0.1,
                BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(0.0, maxCap, maxCap, threshold), 1e-12);
        assertEquals(0.0505,
                BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(10.0, maxCap, maxCap, threshold), 1e-12);
        assertEquals(0.001,
                BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(20.0, maxCap, maxCap, threshold), 1e-12);

        // Above threshold_score: log-linear down to 1e-300 at max_score
        double midAbove = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(60.0, maxCap, maxCap, threshold);
        assertEquals(Math.pow(10.0, -151.5), midAbove, 1e-156);
        assertTrue(midAbove < 0.001);

        double atMax = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(100.0, maxCap, maxCap, threshold);
        double aboveMax = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(450.0, maxCap, maxCap, threshold);
        assertEquals(1e-300, atMax, 1e-305);
        assertEquals(atMax, aboveMax, 0.0, "Scores above max_score must clamp cleanly to max_score");

        // max_score-only capping (no threshold_score) preserves default 2^-score formula up to max_score
        double cappedNoThreshold = BitscoreAndDescriptionIO.convertScoreToSyntheticEvalue(300.0, 50.0, 50.0, -1.0);
        assertEquals(Math.pow(2.0, -50.0), cappedNoThreshold, 1e-20);
    }

    @Test
    public void loadBitscoresSkipsNonNumericHeaderLineAndValidatesSubsequentRows(@TempDir Path tempDir)
            throws Exception {
        Path withHeader = tempDir.resolve("with_header.tsv");
        Files.writeString(withHeader,
                "query_id\ttarget_id\thhsearch_score\n"
                        + "A\tB\t30.0\n"
                        + "B\tA\t10.0\n",
                StandardCharsets.UTF_8);

        BitscoreAndDescriptionIO.BitscoreImportResult result = BitscoreAndDescriptionIO
                .loadBitscores(withHeader.toFile(), 10.0, 100.0, 20.0);
        assertArrayEquals(new String[] { "A", "B" }, result.sequenceNames);
        assertEquals(2, result.blasthits.length);
        assertEquals(Math.pow(10.0, -((3.0) + 297.0 * (10.0 / 80.0))), result.blasthits[0].val[0], 1e-44);
        assertEquals(0.0505, result.blasthits[1].val[0], 1e-9);

        Path badSecondLine = tempDir.resolve("bad_row2.tsv");
        Files.writeString(badSecondLine,
                "id1\tid2\tscore\n"
                        + "A\tB\tnot_a_number\n",
                StandardCharsets.UTF_8);
        assertThrows(java.text.ParseException.class,
                () -> BitscoreAndDescriptionIO.loadBitscores(badSecondLine.toFile(), 10.0));
    }

    @Test
    public void cliParsingValidatesMaxScoreAndThresholdScore() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-infile_bitscores", "scores.tsv",
                "-max_score", "120.5",
                "-threshold_score", "15.0"
        }));
        assertEquals(120.5, Main.maxBitscore, 1e-9);
        assertEquals(15.0, Main.thresholdBitscore, 1e-9);

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-maxscore", "80", "-thresholdscore", "10" }));
        assertEquals(80.0, Main.maxBitscore, 1e-9);
        assertEquals(10.0, Main.thresholdBitscore, 1e-9);

        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-max_score", "0" }));
        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-threshold_score", "-5" }));
        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-max_score", "10", "-threshold_score", "20" }),
                "-max_score < -threshold_score should be rejected");

        String help = Main.buildUsageHelpText();
        assertTrue(help.contains("-max_score"));
        assertTrue(help.contains("-threshold_score"));
    }

    @Test
    public void headlessBitscoresWithHeaderMaxScoreAndThresholdScoreEndToEnd(@TempDir Path tempDir)
            throws Exception {
        Path scoresFile = tempDir.resolve("anchored_scores.tsv");
        Files.writeString(scoresFile,
                "seq1\tseq2\thhsearch_score\n"
                        + "S1\tS2\t2.0\n"
                        + "S2\tS3\t20.0\n"
                        + "S3\tS4\t100.0\n"
                        + "S4\tS1\t500.0\n",
                StandardCharsets.UTF_8);

        Path outClans = tempDir.resolve("anchored_out.clans");

        Main.resetDefaults();
        Main.main(new String[] {
                "-infile_bitscores", scoresFile.toAbsolutePath().toString(),
                "-max_score", "100",
                "-threshold_score", "20",
                "-nographics", "T",
                "-rounds", "2",
                "-saveto", outClans.toAbsolutePath().toString()
        });
        assertTrue(Files.exists(outClans));

        ClusterDataLoadHelper loaded = ClusterData.load_run_from_file(outClans.toFile());
        assertEquals(4, loaded.inaln.length, "Header row must not be registered as sequences");
        assertArrayEquals(new String[] { "S1", "S2", "S3", "S4" },
                Arrays.stream(loaded.inaln).map(s -> s.name).toArray(String[]::new));
        assertEquals(4, loaded.blasthits.length, "Weak edge score=2.0 should remain retained (E=0.0901 <= 0.1)");
        assertEquals(0.0901, loaded.blasthits[0].val[0], 1e-6);
        assertEquals(0.001, loaded.blasthits[1].val[0], 1e-9);
        assertEquals(loaded.blasthits[2].val[0], loaded.blasthits[3].val[0], 0.0,
                "Score 500 above -max_score 100 should clamp to same synthetic E-value as score 100");
    }
}
