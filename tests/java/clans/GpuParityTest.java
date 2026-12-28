package clans;

import static org.junit.jupiter.api.Assertions.*;

import java.io.File;
import java.util.HashMap;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;

import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.algorithms.fruchtermanreingold.CudaFruchtermanReingold;
import clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine;
import clans.algorithms.fruchtermanreingold.LayoutEngineType;
import clans.model.ClusterData;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalHsp;

/**
 * Tests for optional CUDA GPU acceleration, CPU fallback behavior, and CPU vs GPU numerical parity.
 */
public class GpuParityTest {

    @AfterEach
    public void cleanupGlobalFlags() {
        Main.resetDefaults();
        FruchtermanReingoldEngine.useGpuDefault = false;
        FruchtermanReingoldEngine.fixMomentumCopy = true;
    }

    private static ClusterData loadTinyDataset(int cpu, boolean gpu) throws Exception {
        File tinyFile = new File("tests/data/0_tiny.clans").getAbsoluteFile();
        assertTrue(tinyFile.exists(), "Expected test fixture at " + tinyFile.getAbsolutePath());

        ClusterData data = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
                new HashMap<String, Integer>(), 10.0, 0.1, -1f, 0, cpu, false, "", "blastp ", true,
                "makeblastdb -dbtype prot", new String[0], new StringBuffer(), tinyFile.getAbsolutePath());
        data.load_clans_file(tinyFile.getAbsolutePath());
        data.pvalue_threshold = data.pval;
        data.compute_attraction_values();
        if (data.frEngine == null) {
            data.frEngine = new FruchtermanReingoldEngine();
        }
        data.frEngine.setUseGpu(gpu);
        return data;
    }

    @Test
    public void gpuCliFlagParsingAndHelpSummary() {
        Main.resetDefaults();
        assertFalse(Main.useGpu);

        assertTrue(Main.parse_arguments(new String[] { "-gpu" }));
        assertTrue(Main.useGpu);

        assertTrue(Main.parse_arguments(new String[] { "-gpu", "F" }));
        assertFalse(Main.useGpu);

        assertTrue(Main.parse_arguments(new String[] { "-gpu", "T" }));
        assertTrue(Main.useGpu);

        assertTrue(Main.buildUsageHelpText().contains("-gpu"));
    }

    @Test
    public void gpuFallbackToCpuProducesExactParityWhenGpuAbsent() throws Exception {
        Assumptions.assumeFalse(CudaFruchtermanReingold.isAvailable(),
                "Host has an active CUDA GPU; fallback path only triggers when GPU/library is absent");

        ClusterData cpuRef = loadTinyDataset(4, false);
        ClusterMethods.iterateRounds(cpuRef, 20, false);

        ClusterData fallbackRun = loadTinyDataset(4, true);
        ClusterMethods.iterateRounds(fallbackRun, 20, false);

        assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(cpuRef.positions, fallbackRun.positions), 0.0f);
        assertEquals(cpuRef.currcool, fallbackRun.currcool, 1e-12);
    }

    @Test
    public void gpuVsCpuNumericalParityOnTinyClans() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA GPU parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        for (boolean fixMomentum : new boolean[] { true, false }) {
            FruchtermanReingoldEngine.fixMomentumCopy = fixMomentum;

            ClusterData cpuData = loadTinyDataset(4, false);
            BenchmarkRunner.runRoundsBatch(cpuData, 20, 12345L);

            ClusterData gpuData = loadTinyDataset(4, true);
            BenchmarkRunner.runRoundsBatch(gpuData, 20, 12345L);

            float maxDiff = BenchmarkRunner.maxAbsDiff(cpuData.positions, gpuData.positions);
            System.out.printf("GPU vs CPU parity (0_tiny.clans, 20 rounds, fixMomentum=%s): maxDiff=%.3e%n",
                    fixMomentum, maxDiff);
            assertTrue(maxDiff < 1e-3f,
                    "Expected maxDiff < 1e-3 on 0_tiny.clans (fixMomentum=" + fixMomentum + "), got " + maxDiff);
            assertEquals(cpuData.currcool, gpuData.currcool, 1e-12);
            assertEquals(cpuData.rounds, gpuData.rounds);
        }
    }

    @Test
    public void gpuVsCpuNumericalParityOnSyntheticN2000() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA GPU parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        for (boolean is2d : new boolean[] { false, true }) {
            ClusterData cpuData = BenchmarkRunner.createSyntheticDataset(2000, 10, is2d, 8, BenchmarkRunner.DEFAULT_SEED);
            cpuData.frEngine = new FruchtermanReingoldEngine();
            cpuData.frEngine.setUseGpu(false);
            BenchmarkRunner.runRoundsBatch(cpuData, 20, BenchmarkRunner.DEFAULT_SEED);

            ClusterData gpuData = BenchmarkRunner.createSyntheticDataset(2000, 10, is2d, 8, BenchmarkRunner.DEFAULT_SEED);
            gpuData.frEngine = new FruchtermanReingoldEngine();
            gpuData.frEngine.setUseGpu(true);
            BenchmarkRunner.runRoundsBatch(gpuData, 20, BenchmarkRunner.DEFAULT_SEED);

            float maxDiff = BenchmarkRunner.maxAbsDiff(cpuData.positions, gpuData.positions);
            System.out.printf("GPU vs CPU parity (synthetic N=2000, %s, 20 rounds): maxDiff=%.3e%n",
                    is2d ? "2D" : "3D", maxDiff);
            assertTrue(maxDiff < 1e-3f,
                    "Expected maxDiff < 1e-3 on N=2000 (" + (is2d ? "2D" : "3D") + "), got " + maxDiff);
            assertEquals(cpuData.currcool, gpuData.currcool, 1e-12);
            if (is2d) {
                for (int i = 0; i < gpuData.elements; i++) {
                    assertEquals(0.0f, gpuData.positions[i][2], 0.0f);
                }
            }
        }
    }

    @Test
    public void gpuVsCpuWeightedParityOnSyntheticN500() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA GPU weighted parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        ClusterData cpuData = BenchmarkRunner.createSyntheticDataset(500, 10, false, 4, 42L);
        cpuData.weights = new float[cpuData.elements];
        for (int i = 0; i < cpuData.elements; i++) {
            cpuData.weights[i] = 0.5f + (i % 7) * 0.25f;
        }
        cpuData.frEngine = new FruchtermanReingoldEngine();
        cpuData.frEngine.setUseGpu(false);
        BenchmarkRunner.runRoundsBatch(cpuData, 10, 42L);

        ClusterData gpuData = BenchmarkRunner.createSyntheticDataset(500, 10, false, 4, 42L);
        gpuData.weights = cpuData.weights.clone();
        gpuData.frEngine = new FruchtermanReingoldEngine();
        gpuData.frEngine.setUseGpu(true);
        BenchmarkRunner.runRoundsBatch(gpuData, 10, 42L);

        float maxDiff = BenchmarkRunner.maxAbsDiff(cpuData.positions, gpuData.positions);
        System.out.printf("GPU vs CPU weighted parity (synthetic N=500, 10 rounds): maxDiff=%.3e%n", maxDiff);
        assertTrue(maxDiff < 1e-3f, "Expected weighted maxDiff < 1e-3, got " + maxDiff);
    }

    @Test
    public void cliHeadlessLoadRoundsWithGpuSavesMatchingOutput() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA CLI parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        File tinyFile = new File("tests/data/0_tiny.clans").getAbsoluteFile();
        File cpuOut = File.createTempFile("clans_cli_cpu_", ".clans");
        File gpuOut = File.createTempFile("clans_cli_gpu_", ".clans");
        cpuOut.deleteOnExit();
        gpuOut.deleteOnExit();

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-load", tinyFile.getAbsolutePath(), "-rounds", "20", "-cpu", "4", "-gpu", "F",
                "-saveto", cpuOut.getAbsolutePath()
        }));
        Main.resolveDerivedDefaults();
        FruchtermanReingoldEngine.fixMomentumCopy = Main.fixMomentum;
        FruchtermanReingoldEngine.useGpuDefault = Main.useGpu;
        assertTrue(Main.start_computations());

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-load", tinyFile.getAbsolutePath(), "-rounds", "20", "-cpu", "4", "-gpu", "T",
                "-saveto", gpuOut.getAbsolutePath()
        }));
        Main.resolveDerivedDefaults();
        FruchtermanReingoldEngine.fixMomentumCopy = Main.fixMomentum;
        FruchtermanReingoldEngine.useGpuDefault = Main.useGpu;
        assertTrue(Main.start_computations());

        ClusterData cpuLoaded = loadTinyDataset(1, false);
        cpuLoaded.load_clans_file(cpuOut.getAbsolutePath());
        ClusterData gpuLoaded = loadTinyDataset(1, false);
        gpuLoaded.load_clans_file(gpuOut.getAbsolutePath());

        float maxDiff = BenchmarkRunner.maxAbsDiff(cpuLoaded.posarr, gpuLoaded.posarr);
        System.out.printf("CLI headless -gpu T vs CPU (0_tiny.clans, 20 rounds): maxDiff=%.3e%n", maxDiff);
        assertEquals(cpuLoaded.rounds, gpuLoaded.rounds);
        assertEquals(cpuLoaded.currcool, gpuLoaded.currcool, 1e-12);
        assertTrue(maxDiff < 1e-3f, "Expected CLI -gpu T maxDiff < 1e-3, got " + maxDiff);
    }

    @Test
    public void gpuVsCpuNumericalParityAcrossExponents2And3() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA GPU exponent parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        int[][] pairs = {
                { 2, 1 }, { 3, 1 },
                { 1, 2 }, { 1, 3 },
                { 2, 2 }, { 3, 3 },
                { 2, 3 }, { 3, 2 },
                { 4, 4 }
        };
        for (boolean is2d : new boolean[] { false, true }) {
            for (int[] pair : pairs) {
                int attPow = pair[0];
                int repPow = pair[1];
                ClusterData cpuData = BenchmarkRunner.createSyntheticDataset(240, 12, is2d, 4, 98765L);
                ClusterData gpuData = BenchmarkRunner.createSyntheticDataset(240, 12, is2d, 4, 98765L);
                cpuData.maxmove = 0.01f;
                gpuData.maxmove = 0.01f;
                if (cpuData.attractionValues.length > 0) {
                    cpuData.attractionValues[0].att = -0.35f;
                    gpuData.attractionValues[0].att = -0.35f;
                }
                cpuData.attvalpow = attPow;
                cpuData.repvalpow = repPow;
                gpuData.attvalpow = attPow;
                gpuData.repvalpow = repPow;

                cpuData.frEngine = new FruchtermanReingoldEngine();
                cpuData.frEngine.setUseGpu(false);
                BenchmarkRunner.runRoundsBatch(cpuData, 15, 98765L);

                gpuData.frEngine = new FruchtermanReingoldEngine();
                gpuData.frEngine.setUseGpu(true);
                BenchmarkRunner.runRoundsBatch(gpuData, 15, 98765L);
                gpuData.frEngine.releaseGpuResources();

                float maxDiff = BenchmarkRunner.maxAbsDiff(cpuData.positions, gpuData.positions);
                System.out.printf("GPU vs CPU parity (att=%d, rep=%d, %s): maxDiff=%.3e%n",
                        attPow, repPow, is2d ? "2D" : "3D", maxDiff);
                assertTrue(maxDiff < 1e-3f,
                        String.format("Expected maxDiff < 1e-3 for att=%d rep=%d (%s), got %.3e",
                                attPow, repPow, is2d ? "2D" : "3D", maxDiff));
            }
        }
    }

    @Test
    public void gpuVsCpuNumericalParityAcrossAllFiveLayoutEngines() throws Exception {
        Assumptions.assumeTrue(CudaFruchtermanReingold.isAvailable(),
                "Skipping CUDA GPU layout-engine parity check on host without CUDA GPU: "
                        + CudaFruchtermanReingold.getDiagnosticMessage());

        for (LayoutEngineType engine : LayoutEngineType.values()) {
            for (boolean is2d : new boolean[] { false, true }) {
                ClusterData cpuData = BenchmarkRunner.createSyntheticDataset(240, 12, is2d, 4, 24680L);
                ClusterData gpuData = BenchmarkRunner.createSyntheticDataset(240, 12, is2d, 4, 24680L);
                cpuData.maxmove = 0.01f;
                gpuData.maxmove = 0.01f;
                cpuData.layoutEngine = engine;
                gpuData.layoutEngine = engine;

                cpuData.frEngine = new FruchtermanReingoldEngine();
                cpuData.frEngine.setLayoutEngine(engine);
                cpuData.frEngine.setUseGpu(false);
                BenchmarkRunner.runRoundsBatch(cpuData, 15, 24680L);

                gpuData.frEngine = new FruchtermanReingoldEngine();
                gpuData.frEngine.setLayoutEngine(engine);
                gpuData.frEngine.setUseGpu(true);
                BenchmarkRunner.runRoundsBatch(gpuData, 15, 24680L);
                gpuData.frEngine.releaseGpuResources();

                float maxDiff = BenchmarkRunner.maxAbsDiff(cpuData.positions, gpuData.positions);
                System.out.printf("GPU vs CPU parity (engine=%s, %s, 15 rounds): maxDiff=%.3e%n",
                        engine.name(), is2d ? "2D" : "3D", maxDiff);
                assertTrue(maxDiff < 1e-3f,
                        String.format("Expected maxDiff < 1e-3 for engine=%s (%s), got %.3e",
                                engine.name(), is2d ? "2D" : "3D", maxDiff));
                if (is2d) {
                    for (int i = 0; i < gpuData.elements; i++) {
                        assertEquals(0.0f, gpuData.positions[i][2], 0.0f);
                    }
                }
            }
        }
    }

    public static void main(String[] args) throws Exception {
        int passed = 0;
        int skipped = 0;
        int failed = 0;
        GpuParityTest suite = new GpuParityTest();
        for (java.lang.reflect.Method m : GpuParityTest.class.getDeclaredMethods()) {
            if (m.isAnnotationPresent(Test.class)) {
                try {
                    m.invoke(suite);
                    passed++;
                    System.out.println("[PASS] " + m.getName());
                } catch (java.lang.reflect.InvocationTargetException ite) {
                    Throwable cause = ite.getCause();
                    if (cause instanceof org.opentest4j.TestAbortedException) {
                        skipped++;
                        System.out.println("[SKIP] " + m.getName() + ": " + cause.getMessage());
                    } else {
                        failed++;
                        System.err.println("[FAIL] " + m.getName());
                        cause.printStackTrace(System.err);
                    }
                } finally {
                    suite.cleanupGlobalFlags();
                }
            }
        }
        System.out.printf("GpuParityTest summary: passed=%d skipped=%d failed=%d%n", passed, skipped, failed);
        if (failed > 0) {
            System.exit(1);
        }
    }
}
