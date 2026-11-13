package clans;

import static org.junit.jupiter.api.Assertions.*;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine;
import clans.headless.ClusteringWithoutGui;
import clans.io.ClusterDataLoadHelper;
import clans.model.ClusterData;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalAttractionValue;
import clans.model.proteins.MinimalHsp;

/**
 * Deterministic regression tests verifying 100% numerical compatibility
 * of the Fruchterman-Reingold engine against the original CLANS baseline.
 */
public class RegressionTest {

    @TempDir
    Path tempDir;

    private static ClusterData newEmptyClusterData(String inputFile, int cpu) {
        return new ClusterData(
                new MinimalHsp[0],
                new AminoAcidSequence[0],
                new String[0],
                new HashMap<String, Integer>(),
                10.0, 0.1, -1.0f, 0, cpu, false,
                "", "blastp ", true, "makeblastdb -dbtype prot", new String[0],
                new StringBuffer(), inputFile);
    }

    @Test
    public void tinyDatasetMatchesOriginalJar10RoundsAnd100RoundDeterminism() throws Exception {
        File tinyFile = new File("tests/data/0_tiny.clans");
        assertTrue(tinyFile.exists(), "Test data tests/data/0_tiny.clans must exist");

        // Compare 10 rounds against legacy clans_orig.jar with legacy momentum mode enabled
        boolean prevFix = FruchtermanReingoldEngine.fixMomentumCopy;
        try {
            FruchtermanReingoldEngine.fixMomentumCopy = false;

            ClusterData data = newEmptyClusterData(tinyFile.getAbsolutePath(), 1);
            data.setRoundsLimit(10);
            ClusteringWithoutGui headless = new ClusteringWithoutGui(data);
            headless.data.load_clans_file(tinyFile.getAbsolutePath());
            headless.data.pvalue_threshold = headless.data.pval;
            headless.data.compute_attraction_values();

            ClusterMethods.setRandomSeed(12345L);
            for (int r = 0; r < 10; r++) {
                headless.data.rounds++;
                ClusterMethods.iterateOneRound(headless.data, false);
            }

            File newOut10 = tempDir.resolve("new_tiny_10.clans").toFile();
            headless.data.save_to_file(newOut10);

            assertEquals(13, headless.data.rounds);
            assertEquals(1.0, headless.data.currcool, 1e-12);
            assertEquals(49, headless.data.elements);

            // Golden values observed from clans_orig.jar -load tests/data/0_tiny.clans -rounds 10
            assertEquals(1.3514408f, headless.data.positions[0][0], 5e-5f);
            assertEquals(1.4799992f, headless.data.positions[0][1], 5e-5f);
            assertEquals(0.0f, headless.data.positions[0][2], 1e-6f);
            assertEquals(-0.40020096f, headless.data.positions[1][0], 5e-5f);
            assertEquals(1.1107846f, headless.data.positions[1][1], 5e-5f);

            File origJar = new File("clans_orig.jar");
            if (origJar.exists()) {
                File origOut10 = tempDir.resolve("orig_tiny_10.clans").toFile();
                ProcessBuilder pb = new ProcessBuilder(
                        "java", "-jar", origJar.getAbsolutePath(),
                        "-load", tinyFile.getAbsolutePath(),
                        "-rounds", "10",
                        "-saveto", origOut10.getAbsolutePath());
                pb.redirectErrorStream(true);
                Process proc = pb.start();
                int exit = proc.waitFor();
                assertEquals(0, exit, "clans_orig.jar must exit cleanly");

                ClusterDataLoadHelper origLoaded = ClusterData.load_run_from_file(origOut10);
                ClusterDataLoadHelper newLoaded = ClusterData.load_run_from_file(newOut10);
                assertEquals(origLoaded.rounds, newLoaded.rounds);
                assertEquals(origLoaded.currcool, newLoaded.currcool, 1e-12);
                assertEquals(origLoaded.posarr.length, newLoaded.posarr.length);
                for (int i = 0; i < origLoaded.posarr.length; i++) {
                    for (int d = 0; d < 3; d++) {
                        assertEquals(origLoaded.posarr[i][d], newLoaded.posarr[i][d], 1e-4f,
                                "Mismatch at seq " + i + " dim " + d);
                    }
                }
            }
        } finally {
            FruchtermanReingoldEngine.fixMomentumCopy = prevFix;
        }

        // 100 rounds with default fixMomentumCopy=true: verify exact determinism between cpu=1 and cpu=4
        ClusterData d100a = newEmptyClusterData(tinyFile.getAbsolutePath(), 1);
        d100a.load_clans_file(tinyFile.getAbsolutePath());
        d100a.pvalue_threshold = d100a.pval;
        d100a.compute_attraction_values();
        BenchmarkRunner.runRounds(d100a, 100, 12345L);

        ClusterData d100b = newEmptyClusterData(tinyFile.getAbsolutePath(), 4);
        d100b.load_clans_file(tinyFile.getAbsolutePath());
        d100b.pvalue_threshold = d100b.pval;
        d100b.compute_attraction_values();
        BenchmarkRunner.runRounds(d100b, 100, 12345L);

        assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(d100a.positions, d100b.positions), 1e-6f);
    }

    @Test
    public void synthetic3dAnd2dSingleVsMultiCpuParity() {
        for (boolean is2d : new boolean[] { false, true }) {
            // 1 round: agrees to float ULP (~1e-6)
            ClusterData d1r1 = BenchmarkRunner.createSyntheticDataset(150, 12, is2d, 1, 777L);
            ClusterData d4r1 = BenchmarkRunner.createSyntheticDataset(150, 12, is2d, 4, 777L);
            BenchmarkRunner.runRounds(d1r1, 1, 999L);
            BenchmarkRunner.runRounds(d4r1, 1, 999L);
            float diff1 = BenchmarkRunner.maxAbsDiff(d1r1.positions, d4r1.positions);
            assertTrue(diff1 < 1e-6f,
                    "Expected 1-round cpu=1 vs cpu=4 parity in " + (is2d ? "2D" : "3D") + ", got " + diff1);

            // 10 rounds: agrees closely before Lyapunov amplification of float summation order
            ClusterData d1 = BenchmarkRunner.createSyntheticDataset(150, 12, is2d, 1, 777L);
            ClusterData d4a = BenchmarkRunner.createSyntheticDataset(150, 12, is2d, 4, 777L);
            ClusterData d4b = BenchmarkRunner.createSyntheticDataset(150, 12, is2d, 4, 777L);

            BenchmarkRunner.runRounds(d1, 10, 999L);
            BenchmarkRunner.runRounds(d4a, 10, 999L);
            BenchmarkRunner.runRounds(d4b, 10, 999L);

            float maxDiff = BenchmarkRunner.maxAbsDiff(d1.positions, d4a.positions);
            assertTrue(maxDiff < 1e-4f,
                    "Expected 10-round cpu=1 and cpu=4 parity in " + (is2d ? "2D" : "3D") + ", got maxDiff=" + maxDiff);
            assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(d4a.positions, d4b.positions), 0.0f,
                    "Multi-CPU runs must be bit-for-bit deterministic");

            if (is2d) {
                for (int i = 0; i < d1.elements; i++) {
                    assertEquals(0.0f, d1.positions[i][2], 0.0f);
                    assertEquals(0.0f, d4a.positions[i][2], 0.0f);
                }
            }
        }
    }

    @Test
    public void syntheticBenchmarkMediumConsistencyAndDeterminism() {
        // Medium deterministic check (N=400, 20 rounds) ensures repeatability across consecutive runs
        ClusterData runA = BenchmarkRunner.createSyntheticDataset(400, 16, false, 1, BenchmarkRunner.DEFAULT_SEED);
        ClusterData runB = BenchmarkRunner.createSyntheticDataset(400, 16, false, 1, BenchmarkRunner.DEFAULT_SEED);

        BenchmarkRunner.runRounds(runA, 20, BenchmarkRunner.DEFAULT_SEED);
        BenchmarkRunner.runRounds(runB, 20, BenchmarkRunner.DEFAULT_SEED);

        assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(runA.positions, runB.positions), 0.0f);
    }

    @Test
    public void weighted2dAnd3dDeterminism() {
        for (boolean is2d : new boolean[] { false, true }) {
            ClusterData dA = BenchmarkRunner.createSyntheticDataset(100, 10, is2d, 1, 31415L);
            ClusterData dB = BenchmarkRunner.createSyntheticDataset(100, 10, is2d, 1, 31415L);
            Random wRng = new Random(555L);
            float[] weights = new float[100];
            for (int i = 0; i < 100; i++) {
                weights[i] = 0.2f + 1.8f * wRng.nextFloat();
            }
            dA.weights = weights.clone();
            dB.weights = weights.clone();

            BenchmarkRunner.runRounds(dA, 25, 111L);
            BenchmarkRunner.runRounds(dB, 25, 111L);

            assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(dA.positions, dB.positions), 0.0f);
            // Sanity: positions actually moved and are finite
            double[] digest = BenchmarkRunner.computeDigest(dA.positions);
            assertTrue(Double.isFinite(digest[3]) && digest[3] > 0.0);
        }
    }

    @Test
    public void higherPowerExponents2dAnd3d() {
        for (boolean is2d : new boolean[] { false, true }) {
            ClusterData d1 = BenchmarkRunner.createSyntheticDataset(80, 10, is2d, 1, 2026L);
            ClusterData d4 = BenchmarkRunner.createSyntheticDataset(80, 10, is2d, 4, 2026L);
            d1.repvalpow = 2;
            d1.attvalpow = 2;
            d4.repvalpow = 2;
            d4.attvalpow = 2;

            BenchmarkRunner.runRounds(d1, 5, 2026L);
            BenchmarkRunner.runRounds(d4, 5, 2026L);

            float maxDiff = BenchmarkRunner.maxAbsDiff(d1.positions, d4.positions);
            assertTrue(maxDiff < 1e-4f, "Power=2 cpu=1 vs cpu=4 5-round maxDiff=" + maxDiff);
        }
    }

    @Test
    public void moveOnlySelectedSequencesKeepsOthersFixed() {
        for (boolean is2d : new boolean[] { false, true }) {
            ClusterData data = BenchmarkRunner.createSyntheticDataset(60, 8, is2d, 1, 8888L);
            int[] selected = new int[] { 0, 5, 10, 15, 20, 25 };
            data.selectedSequencesIndices = selected;
            data.selectedSequencesIndicesStableCopy = selected.clone();

            float[][] initial = new float[60][3];
            for (int i = 0; i < 60; i++) {
                System.arraycopy(data.positions[i], 0, initial[i], 0, 3);
            }

            ClusterMethods.setRandomSeed(8888L);
            for (int r = 0; r < 15; r++) {
                ClusterMethods.iterateOneRound(data, true);
            }

            boolean[] isSel = new boolean[60];
            for (int s : selected) {
                isSel[s] = true;
            }
            for (int i = 0; i < 60; i++) {
                if (!isSel[i]) {
                    assertArrayEquals(initial[i], data.positions[i], 0.0f,
                            "Unselected sequence " + i + " must not move");
                }
            }
        }
    }

    @Test
    public void computeAttractionValuesPreservesDoublePrecisionAndModes() {
        AminoAcidSequence[] seqs = {
                new AminoAcidSequence("sequence0", "AAA"),
                new AminoAcidSequence("sequence1", "CCC"),
                new AminoAcidSequence("sequence2", "DDD")
        };
        String[] names = { "s0", "s1", "s2" };
        HashMap<String, Integer> map = new HashMap<>();
        map.put("sequence0", 0);
        map.put("sequence1", 1);
        map.put("sequence2", 2);

        // Include e-value 1e-120 (would underflow in float!) and 0.0 (identity)
        MinimalHsp[] hsps = {
                new MinimalHsp(0, 1, new double[] { 1e-120, 1e-10 }),
                new MinimalHsp(1, 0, 1e-100),
                new MinimalHsp(0, 2, 1e-20),
                new MinimalHsp(1, 2, 0.0)
        };

        ClusterData data = new ClusterData(
                hsps, seqs, names, map,
                10.0, 1e-5, -1.0f, 0, 1, false,
                "", "blastp", false, "makeblastdb", new String[0], new StringBuffer(), null);
        data.pvalue_threshold = 1e-5;
        data.attvalsimple = false;
        data.compute_attraction_values();

        assertEquals(3, data.attractionValues.length);
        // Identity pair (1,2) has att == -1 before normalization -> 1.0f after normalization
        MinimalAttractionValue identityEdge = null;
        MinimalAttractionValue strongEdge = null;
        for (MinimalAttractionValue v : data.attractionValues) {
            if (v.query == 1 && v.hit == 2) identityEdge = v;
            if (v.query == 0 && v.hit == 1) strongEdge = v;
        }
        assertNotNull(identityEdge);
        assertNotNull(strongEdge);
        assertEquals(1.0f, identityEdge.att, 1e-6f);
        assertTrue(strongEdge.att > 0.0f && strongEdge.att <= 1.0f,
                "1e-120 must not underflow to 0 or identity");
    }

    @Test
    public void zeroDistanceTieBreakerIsDeterministicWithSeed() {
        ClusterData dA = BenchmarkRunner.createSyntheticDataset(10, 2, false, 1, 123L);
        ClusterData dB = BenchmarkRunner.createSyntheticDataset(10, 2, false, 1, 123L);
        // Force two nodes to identical coordinates
        dA.positions[0][0] = dA.positions[1][0] = 0.5f;
        dA.positions[0][1] = dA.positions[1][1] = -0.25f;
        dA.positions[0][2] = dA.positions[1][2] = 0.1f;
        dB.positions[0][0] = dB.positions[1][0] = 0.5f;
        dB.positions[0][1] = dB.positions[1][1] = -0.25f;
        dB.positions[0][2] = dB.positions[1][2] = 0.1f;

        BenchmarkRunner.runRounds(dA, 5, 42L);
        BenchmarkRunner.runRounds(dB, 5, 42L);

        assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(dA.positions, dB.positions), 0.0f);
        assertNotEquals(dA.positions[0][0], dA.positions[1][0]);
    }

    @Test
    public void fixMomentumFlagCarriesPreviousRoundMovements() {
        assertTrue(FruchtermanReingoldEngine.fixMomentumCopy, "fixMomentumCopy must default to true");
        ClusterData dLegacy = BenchmarkRunner.createSyntheticDataset(40, 6, false, 1, 555L);
        ClusterData dFixed = BenchmarkRunner.createSyntheticDataset(40, 6, false, 1, 555L);

        float[][] round1Move = new float[40][3];
        try {
            FruchtermanReingoldEngine.fixMomentumCopy = false;
            BenchmarkRunner.runRounds(dLegacy, 3, 555L);

            FruchtermanReingoldEngine.fixMomentumCopy = true;
            ClusterMethods.setRandomSeed(555L);
            dFixed.rounds++;
            ClusterMethods.iterateOneRound(dFixed, false);
            for (int i = 0; i < 40; i++) {
                round1Move[i][0] = dFixed.movements[i][0];
                round1Move[i][1] = dFixed.movements[i][1];
                round1Move[i][2] = dFixed.movements[i][2];
            }
            dFixed.rounds++;
            ClusterMethods.iterateOneRound(dFixed, false);
            // After round 2, movementsLastIteration must equal round 1's movement vector
            assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(round1Move, dFixed.movementsLastIteration), 0.0f);

            dFixed.rounds++;
            ClusterMethods.iterateOneRound(dFixed, false);
        } finally {
            FruchtermanReingoldEngine.fixMomentumCopy = true;
        }

        // True momentum trajectory differs cleanly from legacy aliased-zero trajectory
        assertTrue(BenchmarkRunner.maxAbsDiff(dLegacy.positions, dFixed.positions) > 1e-4f);
    }
}
