package clans;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.util.HashMap;
import java.util.Locale;
import java.util.Random;

import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.model.ClusterData;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalAttractionValue;
import clans.model.proteins.MinimalHsp;

/**
 * Deterministic benchmark harness for the Fruchterman-Reingold clustering engine.
 * Generates reproducible synthetic graphs with a fixed RNG seed, warms up the JVM,
 * measures single-threaded and multi-threaded iteration latency, and optionally writes
 * or verifies baseline coordinate snapshots.
 */
public class BenchmarkRunner {

    public static final long DEFAULT_SEED = 424242L;

    public static ClusterData createSyntheticDataset(int n, int edgesPerNode, boolean cluster2d, int cpu, long seed) {
        Random rng = new Random(seed);
        AminoAcidSequence[] seqs = new AminoAcidSequence[n];
        String[] names = new String[n];
        HashMap<String, Integer> namesHash = new HashMap<>((int) (n / 0.75) + 1);
        for (int i = 0; i < n; i++) {
            String internalName = "sequence" + i;
            seqs[i] = new AminoAcidSequence(internalName, "MKT");
            names[i] = "seq_" + i;
            namesHash.put(internalName, i);
        }

        // Deterministic symmetric sparse attraction edges without duplicates
        int totalEdges = (n * edgesPerNode) / 2;
        MinimalAttractionValue[] attvals = new MinimalAttractionValue[totalEdges];
        int idx = 0;
        int stride = Math.max(1, n / Math.max(1, edgesPerNode));
        for (int i = 0; i < n && idx < totalEdges; i++) {
            for (int k = 1; k <= edgesPerNode / 2 && idx < totalEdges; k++) {
                int j = (i + k * stride + rng.nextInt(Math.max(1, stride / 2))) % n;
                if (j == i) {
                    j = (i + 1) % n;
                }
                int q = Math.min(i, j);
                int h = Math.max(i, j);
                float att = 0.05f + 0.95f * rng.nextFloat();
                attvals[idx++] = new MinimalAttractionValue(q, h, att);
            }
        }
        if (idx < totalEdges) {
            MinimalAttractionValue[] trimmed = new MinimalAttractionValue[idx];
            System.arraycopy(attvals, 0, trimmed, 0, idx);
            attvals = trimmed;
        }

        ClusterData data = new ClusterData(
                null, seqs, names, namesHash,
                10.0, 0.1, -1.0f, 0, cpu, false,
                "", "blastp", false, "makeblastdb -dbtype prot", new String[0],
                new StringBuffer(), null);
        data.nographics = true;
        data.elements = n;
        data.cluster2d = cluster2d;
        data.attractionValues = attvals;
        data.cooling = 0.99;
        data.currcool = 1.0;
        data.attfactor = 10.0f;
        data.repfactor = 5.0f;
        data.attvalpow = 1;
        data.repvalpow = 1;
        data.dampening = 0.2f;
        data.minattract = 1.0;
        data.maxmove = 0.1f;

        data.positions = new float[n][3];
        data.movements = new float[n][3];
        data.movementsLastIteration = new float[n][3];
        for (int i = 0; i < n; i++) {
            data.positions[i][0] = rng.nextFloat() * 2.0f - 1.0f;
            data.positions[i][1] = rng.nextFloat() * 2.0f - 1.0f;
            data.positions[i][2] = cluster2d ? 0.0f : (rng.nextFloat() * 2.0f - 1.0f);
        }
        data.posarr = data.positions;
        return data;
    }

    public static double[] computeDigest(float[][] positions) {
        double sx = 0.0;
        double sy = 0.0;
        double sz = 0.0;
        double sabs = 0.0;
        for (int i = 0; i < positions.length; i++) {
            double x = positions[i][0];
            double y = positions[i][1];
            double z = positions[i][2];
            sx += x;
            sy += y;
            sz += z;
            sabs += Math.abs(x) + Math.abs(y) + Math.abs(z);
        }
        return new double[] { sx, sy, sz, sabs };
    }

    public static float maxAbsDiff(float[][] a, float[][] b) {
        float maxDiff = 0.0f;
        for (int i = 0; i < a.length; i++) {
            for (int d = 0; d < 3; d++) {
                float diff = Math.abs(a[i][d] - b[i][d]);
                if (diff > maxDiff) {
                    maxDiff = diff;
                }
            }
        }
        return maxDiff;
    }

    public static float[][] runRounds(ClusterData data, int rounds, long rngSeed) {
        ClusterMethods.setRandomSeed(rngSeed);
        for (int r = 0; r < rounds; r++) {
            data.rounds++;
            ClusterMethods.iterateOneRound(data, false);
        }
        return data.positions;
    }

    public static float[][] runRoundsBatch(ClusterData data, int rounds, long rngSeed) {
        ClusterMethods.setRandomSeed(rngSeed);
        ClusterMethods.iterateRounds(data, rounds, false);
        return data.positions;
    }

    public static void savePositions(File file, float[][] positions) throws IOException {
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(file)))) {
            out.writeInt(positions.length);
            for (int i = 0; i < positions.length; i++) {
                out.writeFloat(positions[i][0]);
                out.writeFloat(positions[i][1]);
                out.writeFloat(positions[i][2]);
            }
        }
    }

    public static float[][] loadPositions(File file) throws IOException {
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(file)))) {
            int n = in.readInt();
            float[][] pos = new float[n][3];
            for (int i = 0; i < n; i++) {
                pos[i][0] = in.readFloat();
                pos[i][1] = in.readFloat();
                pos[i][2] = in.readFloat();
            }
            return pos;
        }
    }

    private static void setUseGpu(ClusterData data, boolean gpu) {
        if (data.frEngine == null) {
            data.frEngine = new clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine();
        }
        data.frEngine.setUseGpu(gpu);
    }

    public static double benchmarkCase(int n, int edgesPerNode, boolean cluster2d, int cpu, boolean gpu,
            int warmupRounds, int measureRounds, File baselineFile, boolean writeBaseline) throws IOException {
        // Warmup
        ClusterData warm = createSyntheticDataset(n, edgesPerNode, cluster2d, cpu, DEFAULT_SEED);
        setUseGpu(warm, gpu);
        runRoundsBatch(warm, warmupRounds, DEFAULT_SEED);

        // Timed run
        ClusterData data = createSyntheticDataset(n, edgesPerNode, cluster2d, cpu, DEFAULT_SEED);
        setUseGpu(data, gpu);
        long t0 = System.nanoTime();
        runRoundsBatch(data, measureRounds, DEFAULT_SEED);
        long t1 = System.nanoTime();

        double totalMs = (t1 - t0) / 1_000_000.0;
        double msPerIter = totalMs / measureRounds;
        double[] digest = computeDigest(data.positions);

        String diffInfo = "";
        if (baselineFile != null) {
            if (writeBaseline) {
                savePositions(baselineFile, data.positions);
                diffInfo = " [baseline saved]";
            } else if (baselineFile.exists()) {
                float[][] ref = loadPositions(baselineFile);
                float maxDiff = maxAbsDiff(ref, data.positions);
                diffInfo = String.format(Locale.US, " maxDiff=%.3e", maxDiff);
            }
        }

        System.out.printf(Locale.US,
                "BENCH N=%d E=%d mode=%s accel=%s cpu=%2d rounds=%d total=%.2f ms ms/iter=%.3f digest=(%.6f,%.6f,%.6f,%.6f)%s%n",
                n, data.attractionValues.length, cluster2d ? "2D" : "3D", gpu ? "GPU" : "CPU", cpu, measureRounds,
                totalMs, msPerIter, digest[0], digest[1], digest[2], digest[3], diffInfo);
        return msPerIter;
    }

    public static void runCudaComparisonBenchmark(int cpuThreads, int warmupRounds, int measureRounds) throws IOException {
        int[] sizes = new int[] { 5000, 20000, 50000 };
        System.out.println("=== CLANS CUDA GPU vs CPU Benchmark (E = 10 * N, 3D) ===");
        System.out.println("CUDA available=" + clans.algorithms.fruchtermanreingold.CudaFruchtermanReingold.isAvailable()
                + " device=" + clans.algorithms.fruchtermanreingold.CudaFruchtermanReingold.getDeviceName()
                + " diag=" + clans.algorithms.fruchtermanreingold.CudaFruchtermanReingold.getDiagnosticMessage());
        for (int n : sizes) {
            ClusterData cpuWarm = createSyntheticDataset(n, 20, false, cpuThreads, DEFAULT_SEED);
            setUseGpu(cpuWarm, false);
            runRoundsBatch(cpuWarm, warmupRounds, DEFAULT_SEED);

            ClusterData cpuData = createSyntheticDataset(n, 20, false, cpuThreads, DEFAULT_SEED);
            setUseGpu(cpuData, false);
            long tc0 = System.nanoTime();
            runRoundsBatch(cpuData, measureRounds, DEFAULT_SEED);
            long tc1 = System.nanoTime();
            double cpuMsIter = (tc1 - tc0) / 1_000_000.0 / measureRounds;

            ClusterData gpuWarm = createSyntheticDataset(n, 20, false, cpuThreads, DEFAULT_SEED);
            setUseGpu(gpuWarm, true);
            runRoundsBatch(gpuWarm, warmupRounds, DEFAULT_SEED);

            ClusterData gpuData = createSyntheticDataset(n, 20, false, cpuThreads, DEFAULT_SEED);
            setUseGpu(gpuData, true);
            long tg0 = System.nanoTime();
            runRoundsBatch(gpuData, measureRounds, DEFAULT_SEED);
            long tg1 = System.nanoTime();
            double gpuMsIter = (tg1 - tg0) / 1_000_000.0 / measureRounds;

            float maxDiff = maxAbsDiff(cpuData.positions, gpuData.positions);
            double speedup = cpuMsIter / gpuMsIter;
            System.out.printf(Locale.US,
                    "CUDA_CMP N=%d E=%d rounds=%d cpu%d=%.3f ms/iter gpu=%.3f ms/iter speedup=%.2fx maxDiff=%.3e%n",
                    n, cpuData.attractionValues.length, measureRounds, cpuThreads,
                    cpuMsIter, gpuMsIter, speedup, maxDiff);
        }
    }

    public static void main(String[] args) throws Exception {
        String baselineDirPath = null;
        boolean writeBaseline = false;
        boolean cudaBench = false;
        int cudaCpu = 64;
        int warmup = 10;
        int measure = 50;
        int[] cpus = new int[] { 1, 4, 8, 16, 32, 64 };

        for (int i = 0; i < args.length; i++) {
            if ("--write-baseline".equals(args[i]) && i + 1 < args.length) {
                baselineDirPath = args[++i];
                writeBaseline = true;
            } else if ("--verify-baseline".equals(args[i]) && i + 1 < args.length) {
                baselineDirPath = args[++i];
                writeBaseline = false;
            } else if ("--cuda-bench".equals(args[i])) {
                cudaBench = true;
            } else if ("--cuda-cpu".equals(args[i]) && i + 1 < args.length) {
                cudaCpu = Integer.parseInt(args[++i]);
            } else if ("--warmup".equals(args[i]) && i + 1 < args.length) {
                warmup = Integer.parseInt(args[++i]);
            } else if ("--measure".equals(args[i]) && i + 1 < args.length) {
                measure = Integer.parseInt(args[++i]);
            } else if ("--cpus".equals(args[i]) && i + 1 < args.length) {
                String[] parts = args[++i].split(",");
                cpus = new int[parts.length];
                for (int k = 0; k < parts.length; k++) {
                    cpus[k] = Integer.parseInt(parts[k].trim());
                }
            }
        }

        if (cudaBench) {
            runCudaComparisonBenchmark(cudaCpu, warmup, measure);
            return;
        }

        File baselineDir = baselineDirPath != null ? new File(baselineDirPath) : null;
        if (baselineDir != null && writeBaseline && !baselineDir.exists()) {
            baselineDir.mkdirs();
        }

        System.out.println("=== CLANS Deterministic FR Benchmark ===");
        for (int cpu : cpus) {
            File f2000 = baselineDir != null ? new File(baselineDir, "n2000_3d_r50.bin") : null;
            benchmarkCase(2000, 20, false, cpu, false, 10, 50, f2000, writeBaseline && cpu == 1);
        }
        for (int cpu : cpus) {
            File f5000 = baselineDir != null ? new File(baselineDir, "n5000_3d_r20.bin") : null;
            benchmarkCase(5000, 20, false, cpu, false, 5, 20, f5000, writeBaseline && cpu == 1);
        }
    }
}
