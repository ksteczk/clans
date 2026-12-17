package clans.algorithms.fruchtermanreingold;

import java.util.Arrays;
import java.util.Random;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.locks.LockSupport;

import clans.model.ClusterData;
import clans.model.proteins.MinimalAttractionValue;

/**
 * High-performance, GUI-free Fruchterman-Reingold force-directed layout engine.
 * <p>
 * Optimizations over the original implementation:
 * <ul>
 *   <li>Flat Structure-of-Arrays (SoA) primitive arrays for node positions and movements, eliminating pointer chasing and enabling JIT auto-vectorization.</li>
 *   <li>Flattened primitive edge arrays and CSR adjacency lists for lock-free, race-free parallel attraction accumulation.</li>
 *   <li>Reusable persistent daemon worker pool with hybrid spin-park barrier, eliminating per-round OS thread creation overhead.</li>
 *   <li>Zero per-iteration heap allocations and algebraic fast paths for default exponents ({@code repvalpow=1}, {@code attvalpow=1}).</li>
 * </ul>
 */
public final class FruchtermanReingoldEngine {

    /**
     * When {@code true} (default), properly carries over previous-round movement vectors for momentum dampening.
     * When {@code false} (opt-out via {@code -fixmomentum F}), preserves the legacy behavior of
     * {@code ClusterMethods.shiftMovementsToLastMovements} where {@code movementsLastIteration} is zeroed every round.
     */
    public static volatile boolean fixMomentumCopy = true;

    /**
     * When {@code true}, single-CPU unweighted repulsion uses triangular symmetry {@code j = i+1..n-1} (half the pairs);
     * when {@code false}, uses full {@code j != i} scan into scalar accumulators (SIMD-vectorizable).
     */
    public static volatile boolean useTriangularSingleCpu = false;

    /**
     * Global default for GPU (CUDA) acceleration ({@code -gpu T/f}). Defaults to {@code false}.
     */
    public static volatile boolean useGpuDefault = false;

    private volatile Boolean useGpuOverride = null;
    private CudaFruchtermanReingold cudaContext = null;
    private boolean gpuFallbackWarned = false;

    private int capacity = 0;
    private float[] posX = new float[0];
    private float[] posY = new float[0];
    private float[] posZ = new float[0];
    private float[] moveX = new float[0];
    private float[] moveY = new float[0];
    private float[] moveZ = new float[0];
    private float[] lastMoveX = new float[0];
    private float[] lastMoveY = new float[0];
    private float[] lastMoveZ = new float[0];
    private boolean[] selectedMask = new boolean[0];
    private byte[] selectedByteMask = new byte[0];

    // Cached flattened edge list + CSR adjacency
    private MinimalAttractionValue[] cachedAttRef = null;
    private int cachedAttLen = -1;
    private int cachedN = -1;
    private int[] attQuery = new int[0];
    private int[] attHit = new int[0];
    private float[] attVal = new float[0];
    private int edgeCount = 0;

    private int[] adjHead = new int[0];
    private int[] adjPeer = new int[0];
    private float[] adjAtt = new float[0];
    private int directedEdgeCount = 0;

    private int lastMomentumRound = -1;

    public void setUseGpu(boolean useGpu) {
        this.useGpuOverride = Boolean.valueOf(useGpu);
    }

    public boolean isUseGpu() {
        Boolean ov = this.useGpuOverride;
        return ov != null ? ov.booleanValue() : useGpuDefault;
    }

    /**
     * Releases any native CUDA context / VRAM buffers held by this engine instance.
     */
    public synchronized void releaseGpuResources() {
        if (cudaContext != null) {
            try {
                cudaContext.close();
            } catch (Exception ignored) {
            }
            cudaContext = null;
        }
    }

    private static final ConcurrentHashMap<Integer, PersistentPool> POOLS = new ConcurrentHashMap<>();

    private static PersistentPool getPool(int cpu) {
        Integer key = Integer.valueOf(cpu);
        PersistentPool pool = POOLS.get(key);
        if (pool == null) {
            PersistentPool created = new PersistentPool(cpu);
            pool = POOLS.putIfAbsent(key, created);
            if (pool == null) {
                pool = created;
            } else {
                created.shutdown();
            }
        }
        return pool;
    }

    private void ensureNodeCapacity(int n) {
        if (n > capacity) {
            capacity = n;
            posX = new float[n];
            posY = new float[n];
            posZ = new float[n];
            moveX = new float[n];
            moveY = new float[n];
            moveZ = new float[n];
            lastMoveX = new float[n];
            lastMoveY = new float[n];
            lastMoveZ = new float[n];
            selectedMask = new boolean[n];
            selectedByteMask = new byte[n];
        }
    }

    private void ensureEdgesCached(MinimalAttractionValue[] attvals, int n) {
        int len = attvals == null ? 0 : attvals.length;
        if (cachedAttRef == attvals && cachedAttLen == len && cachedN == n) {
            return;
        }
        cachedAttRef = attvals;
        cachedAttLen = len;
        cachedN = n;
        edgeCount = len;

        if (attQuery.length < len) {
            attQuery = new int[len];
            attHit = new int[len];
            attVal = new float[len];
        }

        int[] deg = new int[n];
        int directedCount = 0;
        for (int e = 0; e < len; e++) {
            MinimalAttractionValue mv = attvals[e];
            int q = mv.query;
            int h = mv.hit;
            attQuery[e] = q;
            attHit[e] = h;
            attVal[e] = mv.att;
            if (q != h && q >= 0 && q < n && h >= 0 && h < n) {
                deg[q]++;
                deg[h]++;
                directedCount += 2;
            }
        }
        this.directedEdgeCount = directedCount;

        if (adjHead.length < n + 1) {
            adjHead = new int[n + 1];
        }
        adjHead[0] = 0;
        for (int i = 0; i < n; i++) {
            adjHead[i + 1] = adjHead[i] + deg[i];
        }

        if (adjPeer.length < directedCount) {
            adjPeer = new int[directedCount];
            adjAtt = new float[directedCount];
        }

        int[] cursor = Arrays.copyOf(adjHead, n);
        for (int e = 0; e < len; e++) {
            int q = attQuery[e];
            int h = attHit[e];
            float a = attVal[e];
            if (q != h && q >= 0 && q < n && h >= 0 && h < n) {
                int posQ = cursor[q]++;
                adjPeer[posQ] = h;
                adjAtt[posQ] = a;
                int posH = cursor[h]++;
                adjPeer[posH] = q;
                adjAtt[posH] = a;
            }
        }
    }

    /**
     * Executes {@code rounds} iterations as a single batch (using VRAM-resident CUDA kernels when GPU is enabled
     * and available, otherwise falling back cleanly to {@link #iterateOneRound(ClusterData, boolean)} on CPU).
     * Unlike {@code iterateOneRound}, callers must NOT pre-increment {@code data.rounds}; this method advances
     * {@code data.rounds} by {@code rounds}.
     */
    public void iterateBatch(ClusterData data, int rounds, boolean moveOnlySelected) {
        if (rounds <= 0) {
            return;
        }
        if (data.elements <= 0) {
            for (int r = 0; r < rounds; r++) {
                data.rounds++;
                data.currcool = data.currcool * data.cooling;
            }
            return;
        }
        if (isUseGpu() && tryRunGpu(data, rounds, data.rounds + 1, moveOnlySelected)) {
            data.rounds += rounds;
            return;
        }
        for (int r = 0; r < rounds; r++) {
            data.rounds++;
            iterateOneRound(data, moveOnlySelected);
        }
    }

    public void iterateOneRound(ClusterData data, boolean moveOnlySelected) {
        final int n = data.elements;
        if (n <= 0) {
            data.currcool = data.currcool * data.cooling;
            return;
        }

        if (isUseGpu() && tryRunGpu(data, 1, data.rounds, moveOnlySelected)) {
            return;
        }

        ensureNodeCapacity(n);

        final float[][] positions = data.positions;
        final float[][] movements = data.movements;
        final float[][] movementsLast = data.movementsLastIteration;

        // Pack positions into SoA arrays (fast sequential read)
        for (int i = 0; i < n; i++) {
            float[] p = positions[i];
            posX[i] = p[0];
            posY[i] = p[1];
            posZ[i] = p[2];
        }

        if (fixMomentumCopy) {
            if (lastMomentumRound == data.rounds - 1 && data.rounds > 0) {
                System.arraycopy(moveX, 0, lastMoveX, 0, n);
                System.arraycopy(moveY, 0, lastMoveY, 0, n);
                System.arraycopy(moveZ, 0, lastMoveZ, 0, n);
            } else if (movements != null) {
                for (int i = 0; i < n; i++) {
                    float[] m = movements[i];
                    lastMoveX[i] = m[0];
                    lastMoveY[i] = m[1];
                    lastMoveZ[i] = m[2];
                }
            } else {
                Arrays.fill(lastMoveX, 0, n, 0f);
                Arrays.fill(lastMoveY, 0, n, 0f);
                Arrays.fill(lastMoveZ, 0, n, 0f);
            }
            lastMomentumRound = data.rounds;
        }

        Arrays.fill(moveX, 0, n, 0f);
        Arrays.fill(moveY, 0, n, 0f);
        Arrays.fill(moveZ, 0, n, 0f);

        if (data.attractionValues != null) {
            synchronized (data.attractionValues) {
                ensureEdgesCached(data.attractionValues, n);
            }
        } else {
            ensureEdgesCached(null, n);
        }

        final boolean is2d = data.cluster2d;
        final double minattract = data.minattract;
        final int repvalpow = data.repvalpow;
        final float repfactor = data.repfactor;
        final int attvalpow = data.attvalpow;
        final float attfactor = data.attfactor;
        final float maxmove = data.maxmove;
        final float[] weights = data.weights;
        final int cpu = Math.max(1, data.cpu);

        if (moveOnlySelected) {
            computeSelectedOnly(data, n, cpu, is2d, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove, weights);
        } else if (cpu == 1) {
            computeSingleCpuAll(n, is2d, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove, weights);
        } else {
            computeManyCpusAll(n, cpu, is2d, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove, weights);
        }

        // Apply movement
        data.currcool = data.currcool * data.cooling;
        final double currcool = data.currcool;
        final float multdamp = 1.0f - data.dampening;
        final boolean useMomentum = fixMomentumCopy;

        if (moveOnlySelected) {
            int[] sel = data.selectedSequencesIndicesStableCopy;
            if (sel != null) {
                if (is2d) {
                    for (int k = 0; k < sel.length; k++) {
                        int i = sel[k];
                        float mx = moveX[i];
                        float my = moveY[i];
                        float sx = useMomentum ? (lastMoveX[i] * multdamp + mx) : (mx * multdamp + mx);
                        float sy = useMomentum ? (lastMoveY[i] * multdamp + my) : (my * multdamp + my);
                        posX[i] += (currcool * sx);
                        posY[i] += (currcool * sy);
                        positions[i][0] = posX[i];
                        positions[i][1] = posY[i];
                    }
                } else {
                    for (int k = 0; k < sel.length; k++) {
                        int i = sel[k];
                        float mx = moveX[i];
                        float my = moveY[i];
                        float mz = moveZ[i];
                        float sx = useMomentum ? (lastMoveX[i] * multdamp + mx) : (mx * multdamp + mx);
                        float sy = useMomentum ? (lastMoveY[i] * multdamp + my) : (my * multdamp + my);
                        float sz = useMomentum ? (lastMoveZ[i] * multdamp + mz) : (mz * multdamp + mz);
                        posX[i] += (currcool * sx);
                        posY[i] += (currcool * sy);
                        posZ[i] += (currcool * sz);
                        positions[i][0] = posX[i];
                        positions[i][1] = posY[i];
                        positions[i][2] = posZ[i];
                    }
                }
            }
        } else {
            if (is2d) {
                if (useMomentum) {
                    for (int i = 0; i < n; i++) {
                        posX[i] += (currcool * (lastMoveX[i] * multdamp + moveX[i]));
                        posY[i] += (currcool * (lastMoveY[i] * multdamp + moveY[i]));
                        float[] p = positions[i];
                        p[0] = posX[i];
                        p[1] = posY[i];
                    }
                } else {
                    for (int i = 0; i < n; i++) {
                        float mx = moveX[i];
                        float my = moveY[i];
                        posX[i] += (currcool * (mx * multdamp + mx));
                        posY[i] += (currcool * (my * multdamp + my));
                        float[] p = positions[i];
                        p[0] = posX[i];
                        p[1] = posY[i];
                    }
                }
            } else {
                if (useMomentum) {
                    for (int i = 0; i < n; i++) {
                        posX[i] += (currcool * (lastMoveX[i] * multdamp + moveX[i]));
                        posY[i] += (currcool * (lastMoveY[i] * multdamp + moveY[i]));
                        posZ[i] += (currcool * (lastMoveZ[i] * multdamp + moveZ[i]));
                        float[] p = positions[i];
                        p[0] = posX[i];
                        p[1] = posY[i];
                        p[2] = posZ[i];
                    }
                } else {
                    for (int i = 0; i < n; i++) {
                        float mx = moveX[i];
                        float my = moveY[i];
                        float mz = moveZ[i];
                        posX[i] += (currcool * (mx * multdamp + mx));
                        posY[i] += (currcool * (my * multdamp + my));
                        posZ[i] += (currcool * (mz * multdamp + mz));
                        float[] p = positions[i];
                        p[0] = posX[i];
                        p[1] = posY[i];
                        p[2] = posZ[i];
                    }
                }
            }
        }

        // Keep data.movements synchronized for callers that inspect or subset it (e.g. GUI zoom)
        if (movements != null) {
            for (int i = 0; i < n; i++) {
                float[] m = movements[i];
                m[0] = moveX[i];
                m[1] = moveY[i];
                m[2] = moveZ[i];
            }
        }
        if (useMomentum && movementsLast != null) {
            for (int i = 0; i < n; i++) {
                float[] ml = movementsLast[i];
                ml[0] = lastMoveX[i];
                ml[1] = lastMoveY[i];
                ml[2] = lastMoveZ[i];
            }
        }
    }

    private void warnGpuFallback(String reason) {
        if (!gpuFallbackWarned) {
            gpuFallbackWarned = true;
            System.err.println("WARNING: -gpu T requested, but CUDA GPU acceleration is unavailable ("
                    + reason + "). Falling back to multi-threaded CPU engine.");
        }
    }

    private boolean tryRunGpu(ClusterData data, int rounds, int firstRoundNumber, boolean moveOnlySelected) {
        if (!CudaFruchtermanReingold.isAvailable()) {
            warnGpuFallback(CudaFruchtermanReingold.getDiagnosticMessage());
            return false;
        }
        try {
            if (cudaContext == null) {
                cudaContext = CudaFruchtermanReingold.create();
            }
            final int n = data.elements;
            ensureNodeCapacity(n);

            final float[][] positions = data.positions;
            final float[][] movements = data.movements;
            final float[][] movementsLast = data.movementsLastIteration;
            final boolean is2d = data.cluster2d;
            final boolean useMomentum = fixMomentumCopy;

            for (int i = 0; i < n; i++) {
                float[] p = positions[i];
                posX[i] = p[0];
                posY[i] = p[1];
                posZ[i] = p[2];
            }

            if (useMomentum) {
                if (lastMomentumRound == firstRoundNumber - 1 && firstRoundNumber > 0) {
                    System.arraycopy(moveX, 0, lastMoveX, 0, n);
                    System.arraycopy(moveY, 0, lastMoveY, 0, n);
                    System.arraycopy(moveZ, 0, lastMoveZ, 0, n);
                } else if (movements != null) {
                    for (int i = 0; i < n; i++) {
                        float[] m = movements[i];
                        lastMoveX[i] = m[0];
                        lastMoveY[i] = m[1];
                        lastMoveZ[i] = m[2];
                    }
                } else {
                    Arrays.fill(lastMoveX, 0, n, 0f);
                    Arrays.fill(lastMoveY, 0, n, 0f);
                    Arrays.fill(lastMoveZ, 0, n, 0f);
                }
            }

            boolean effectiveSelected = false;
            if (moveOnlySelected) {
                int[] sel = data.selectedSequencesIndicesStableCopy;
                if (sel == null || sel.length == 0) {
                    for (int r = 0; r < rounds; r++) {
                        data.currcool = data.currcool * data.cooling;
                    }
                    return true;
                }
                Arrays.fill(selectedByteMask, 0, n, (byte) 0);
                for (int k = 0; k < sel.length; k++) {
                    int idx = sel[k];
                    if (idx >= 0 && idx < n) {
                        selectedByteMask[idx] = (byte) 1;
                    }
                }
                effectiveSelected = true;
            }

            if (data.attractionValues != null) {
                synchronized (data.attractionValues) {
                    ensureEdgesCached(data.attractionValues, n);
                }
            } else {
                ensureEdgesCached(null, n);
            }

            double updatedCool = cudaContext.runBatch(
                    n, rounds, is2d, useMomentum, effectiveSelected,
                    cachedAttRef, cachedAttLen, adjHead, adjPeer, adjAtt, directedEdgeCount,
                    data.weights, selectedByteMask,
                    posX, posY, posZ,
                    moveX, moveY, moveZ,
                    lastMoveX, lastMoveY, lastMoveZ,
                    data.currcool, data.cooling,
                    (float) data.minattract, data.repvalpow, data.repfactor,
                    data.attvalpow, data.attfactor, data.maxmove, data.dampening);

            data.currcool = updatedCool;
            if (useMomentum) {
                lastMomentumRound = firstRoundNumber + rounds - 1;
            }

            if (effectiveSelected) {
                int[] sel = data.selectedSequencesIndicesStableCopy;
                for (int k = 0; k < sel.length; k++) {
                    int i = sel[k];
                    float[] p = positions[i];
                    p[0] = posX[i];
                    p[1] = posY[i];
                    if (!is2d) {
                        p[2] = posZ[i];
                    }
                }
            } else {
                for (int i = 0; i < n; i++) {
                    float[] p = positions[i];
                    p[0] = posX[i];
                    p[1] = posY[i];
                    if (!is2d) {
                        p[2] = posZ[i];
                    }
                }
            }

            if (movements != null) {
                for (int i = 0; i < n; i++) {
                    float[] m = movements[i];
                    m[0] = moveX[i];
                    m[1] = moveY[i];
                    m[2] = moveZ[i];
                }
            }
            if (useMomentum && movementsLast != null) {
                for (int i = 0; i < n; i++) {
                    float[] ml = movementsLast[i];
                    ml[0] = lastMoveX[i];
                    ml[1] = lastMoveY[i];
                    ml[2] = lastMoveZ[i];
                }
            }
            return true;
        } catch (Throwable t) {
            if (cudaContext != null) {
                cudaContext.close();
                cudaContext = null;
            }
            warnGpuFallback(t.getMessage() != null ? t.getMessage() : t.getClass().getSimpleName());
            return false;
        }
    }

    private void computeSingleCpuAll(int n, boolean is2d, double minattract, int repvalpow,
            float repfactor, int attvalpow, float attfactor, float maxmove, float[] weights) {

        final float[] px = this.posX;
        final float[] py = this.posY;
        final float[] pz = this.posZ;
        final float[] mx = this.moveX;
        final float[] my = this.moveY;
        final float[] mz = this.moveZ;

        if (useTriangularSingleCpu && weights == null) {
            computeTriangularRepulsionUnweighted(n, is2d, minattract, repvalpow, repfactor, px, py, pz, mx, my, mz);
            accumulateAttractionFlatUnweighted(is2d, attvalpow, attfactor, px, py, pz, mx, my, mz);
            normalizeAndClamp(0, n, n, is2d, maxmove, mx, my, mz);
            return;
        }

        if (weights == null) {
            // Vectorizable node-centric repulsion + CSR attraction + normalize in one sweep per node
            computeSliceUnweighted(0, n, n, is2d, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove,
                    px, py, pz, mx, my, mz, adjHead, adjPeer, adjAtt);
            return;
        }

        // Weighted single-CPU path (preserves original weight semantics)
        computeTriangularRepulsionWeighted(n, is2d, minattract, repvalpow, repfactor, weights, px, py, pz, mx, my, mz);
        accumulateAttractionFlatWeighted(is2d, attvalpow, attfactor, weights, px, py, pz, mx, my, mz);
        normalizeAndClamp(0, n, n, is2d, maxmove, mx, my, mz);
    }

    private void computeManyCpusAll(int n, int cpu, boolean is2d, double minattract, int repvalpow,
            float repfactor, int attvalpow, float attfactor, float maxmove, float[] weights) {

        final int effectiveCpu = Math.min(cpu, n);
        if (effectiveCpu <= 1) {
            computeSingleCpuAll(n, is2d, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove, weights);
            return;
        }

        final float[] px = this.posX;
        final float[] py = this.posY;
        final float[] pz = this.posZ;
        final float[] mx = this.moveX;
        final float[] my = this.moveY;
        final float[] mz = this.moveZ;
        final int[] head = this.adjHead;
        final int[] peer = this.adjPeer;
        final float[] att = this.adjAtt;

        PersistentPool pool = getPool(effectiveCpu);
        pool.execute((workerId, totalWorkers) -> {
            int chunk = n / totalWorkers;
            int start = workerId * chunk;
            int end = (workerId == totalWorkers - 1) ? n : (start + chunk);
            if (weights == null) {
                computeSliceUnweighted(start, end, n, is2d, minattract, repvalpow, repfactor,
                        attvalpow, attfactor, maxmove, px, py, pz, mx, my, mz, head, peer, att);
            } else {
                computeSliceWeighted(start, end, n, is2d, minattract, repvalpow, repfactor,
                        attvalpow, attfactor, maxmove, weights, px, py, pz, mx, my, mz, head, peer, att);
            }
        });
    }

    private static void computeSliceUnweighted(
            int start, int end, int n, boolean is2d,
            double minattract, int repvalpow, double repfac,
            int attvalpow, double attfactor, double maxmove,
            float[] px, float[] py, float[] pz,
            float[] mx, float[] my, float[] mz,
            int[] head, int[] peer, float[] att) {

        final double invN = 1.0 / n;

        if (is2d) {
            for (int i = start; i < end; i++) {
                double xi = px[i];
                double yi = py[i];
                double ax = -xi * minattract;
                double ay = -yi * minattract;

                if (repvalpow == 1) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float inv = rf / (dx * dx + dy * dy);
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float inv = rf / (dx * dx + dy * dy);
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    ax += sx;
                    ay += sy;
                } else if (repvalpow == 2) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float d2 = dx * dx + dy * dy;
                        float inv = rf / (d2 * (float) Math.sqrt(d2));
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float d2 = dx * dx + dy * dy;
                        float inv = rf / (d2 * (float) Math.sqrt(d2));
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    ax += sx;
                    ay += sy;
                } else if (repvalpow == 3) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float d2 = dx * dx + dy * dy;
                        float inv = rf / (d2 * d2);
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float d2 = dx * dx + dy * dy;
                        float inv = rf / (d2 * d2);
                        sx -= dx * inv;
                        sy -= dy * inv;
                    }
                    ax += sx;
                    ay += sy;
                } else {
                    for (int j = 0; j < n; j++) {
                        if (j == i) continue;
                        double dx = px[j] - xi;
                        double dy = py[j] - yi;
                        double d2 = dx * dx + dy * dy;
                        if (d2 == 0.0) {
                            ax = Double.NaN;
                            break;
                        }
                        double inv;
                        if (repvalpow > 0 && (repvalpow & 1) == 1) {
                            inv = repfac / powInt(d2, (repvalpow + 1) >>> 1);
                        } else {
                            double dist = Math.sqrt(d2);
                            inv = repfac / (powInt(dist, repvalpow) * dist);
                        }
                        ax -= dx * inv;
                        ay -= dy * inv;
                    }
                }

                finishNode2d(i, n, invN, minattract, repvalpow, repfac, attvalpow, attfactor, maxmove,
                        xi, yi, ax, ay, px, py, mx, my, mz, head, peer, att);
            }
        } else {
            for (int i = start; i < end; i++) {
                double xi = px[i];
                double yi = py[i];
                double zi = pz[i];
                double ax = -xi * minattract;
                double ay = -yi * minattract;
                double az = -zi * minattract;

                if (repvalpow == 1) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    final float zif = (float) zi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    float sz = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float inv = rf / (dx * dx + dy * dy + dz * dz);
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float inv = rf / (dx * dx + dy * dy + dz * dz);
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    ax += sx;
                    ay += sy;
                    az += sz;
                } else if (repvalpow == 2) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    final float zif = (float) zi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    float sz = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float d2 = dx * dx + dy * dy + dz * dz;
                        float inv = rf / (d2 * (float) Math.sqrt(d2));
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float d2 = dx * dx + dy * dy + dz * dz;
                        float inv = rf / (d2 * (float) Math.sqrt(d2));
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    ax += sx;
                    ay += sy;
                    az += sz;
                } else if (repvalpow == 3) {
                    final float rf = (float) repfac;
                    final float xif = (float) xi;
                    final float yif = (float) yi;
                    final float zif = (float) zi;
                    float sx = 0.0f;
                    float sy = 0.0f;
                    float sz = 0.0f;
                    for (int j = 0; j < i; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float d2 = dx * dx + dy * dy + dz * dz;
                        float inv = rf / (d2 * d2);
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    for (int j = i + 1; j < n; j++) {
                        float dx = px[j] - xif;
                        float dy = py[j] - yif;
                        float dz = pz[j] - zif;
                        float d2 = dx * dx + dy * dy + dz * dz;
                        float inv = rf / (d2 * d2);
                        sx -= dx * inv;
                        sy -= dy * inv;
                        sz -= dz * inv;
                    }
                    ax += sx;
                    ay += sy;
                    az += sz;
                } else {
                    for (int j = 0; j < n; j++) {
                        if (j == i) continue;
                        double dx = px[j] - xi;
                        double dy = py[j] - yi;
                        double dz = pz[j] - zi;
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 == 0.0) {
                            ax = Double.NaN;
                            break;
                        }
                        double inv;
                        if (repvalpow > 0 && (repvalpow & 1) == 1) {
                            inv = repfac / powInt(d2, (repvalpow + 1) >>> 1);
                        } else {
                            double dist = Math.sqrt(d2);
                            inv = repfac / (powInt(dist, repvalpow) * dist);
                        }
                        ax -= dx * inv;
                        ay -= dy * inv;
                        az -= dz * inv;
                    }
                }

                finishNode3d(i, n, invN, minattract, repvalpow, repfac, attvalpow, attfactor, maxmove,
                        xi, yi, zi, ax, ay, az, px, py, pz, mx, my, mz, head, peer, att);
            }
        }
    }

    private static void finishNode2d(
            int i, int n, double invN, double minattract, int repvalpow, double repfac,
            int attvalpow, double attfactor, double maxmove,
            double xi, double yi, double ax, double ay,
            float[] px, float[] py, float[] mx, float[] my, float[] mz,
            int[] head, int[] peer, float[] att) {

        if (!Double.isFinite(ax) || !Double.isFinite(ay)) {
            double[] fallback = fallbackRepulsion2d(i, n, xi, yi, minattract, repvalpow, repfac, px, py);
            ax = fallback[0];
            ay = fallback[1];
        }

        int eStart = head[i];
        int eEnd = head[i + 1];
        if (attvalpow == 1) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                if (a >= 0.0) {
                    double f = a * attfactor;
                    ax += dx * f;
                    ay += dy * f;
                } else {
                    double d2 = dx * dx + dy * dy;
                    if (d2 != 0.0) {
                        double f = -1.0 / (d2 * a * attfactor);
                        ax += dx * f;
                        ay += dy * f;
                    }
                }
            }
        } else if (attvalpow == 2) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double d2 = dx * dx + dy * dy;
                if (a >= 0.0) {
                    double f = a * attfactor * Math.sqrt(d2);
                    ax += dx * f;
                    ay += dy * f;
                } else if (d2 != 0.0) {
                    double f = -1.0 / (a * attfactor * d2 * Math.sqrt(d2));
                    ax += dx * f;
                    ay += dy * f;
                }
            }
        } else if (attvalpow == 3) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double d2 = dx * dx + dy * dy;
                if (a >= 0.0) {
                    double f = a * attfactor * d2;
                    ax += dx * f;
                    ay += dy * f;
                } else if (d2 != 0.0) {
                    double f = -1.0 / (a * attfactor * d2 * d2);
                    ax += dx * f;
                    ay += dy * f;
                }
            }
        } else {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double d2 = dx * dx + dy * dy;
                if (d2 != 0.0) {
                    double f;
                    if (a >= 0.0 && attvalpow >= 1) {
                        if ((attvalpow & 1) == 1) {
                            f = a * attfactor * powInt(d2, (attvalpow - 1) >>> 1);
                        } else {
                            f = a * attfactor * Math.sqrt(d2) * powInt(d2, (attvalpow - 2) >>> 1);
                        }
                    } else {
                        double dist = Math.sqrt(d2);
                        double totalmove = a * attfactor * powInt(dist, attvalpow);
                        if (a < 0.0) {
                            totalmove = -1.0 / totalmove;
                        }
                        f = totalmove / dist;
                    }
                    ax += dx * f;
                    ay += dy * f;
                }
            }
        }

        double vx = ax * invN;
        double vy = ay * invN;
        double totaldist = Math.sqrt(vx * vx + vy * vy);
        if (totaldist > maxmove) {
            double scale = maxmove / totaldist;
            vx *= scale;
            vy *= scale;
        }
        mx[i] = (float) vx;
        my[i] = (float) vy;
        mz[i] = 0.0f;
    }

    private static void finishNode3d(
            int i, int n, double invN, double minattract, int repvalpow, double repfac,
            int attvalpow, double attfactor, double maxmove,
            double xi, double yi, double zi, double ax, double ay, double az,
            float[] px, float[] py, float[] pz, float[] mx, float[] my, float[] mz,
            int[] head, int[] peer, float[] att) {

        if (!Double.isFinite(ax) || !Double.isFinite(ay) || !Double.isFinite(az)) {
            double[] fallback = fallbackRepulsion3d(i, n, xi, yi, zi, minattract, repvalpow, repfac, px, py, pz);
            ax = fallback[0];
            ay = fallback[1];
            az = fallback[2];
        }

        int eStart = head[i];
        int eEnd = head[i + 1];
        if (attvalpow == 1) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double dz = pz[p] - zi;
                if (a >= 0.0) {
                    double f = a * attfactor;
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                } else {
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 != 0.0) {
                        double f = -1.0 / (d2 * a * attfactor);
                        ax += dx * f;
                        ay += dy * f;
                        az += dz * f;
                    }
                }
            }
        } else if (attvalpow == 2) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double dz = pz[p] - zi;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (a >= 0.0) {
                    double f = a * attfactor * Math.sqrt(d2);
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                } else if (d2 != 0.0) {
                    double f = -1.0 / (a * attfactor * d2 * Math.sqrt(d2));
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                }
            }
        } else if (attvalpow == 3) {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double dz = pz[p] - zi;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (a >= 0.0) {
                    double f = a * attfactor * d2;
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                } else if (d2 != 0.0) {
                    double f = -1.0 / (a * attfactor * d2 * d2);
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                }
            }
        } else {
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double dz = pz[p] - zi;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 != 0.0) {
                    double f;
                    if (a >= 0.0 && attvalpow >= 1) {
                        if ((attvalpow & 1) == 1) {
                            f = a * attfactor * powInt(d2, (attvalpow - 1) >>> 1);
                        } else {
                            f = a * attfactor * Math.sqrt(d2) * powInt(d2, (attvalpow - 2) >>> 1);
                        }
                    } else {
                        double dist = Math.sqrt(d2);
                        double totalmove = a * attfactor * powInt(dist, attvalpow);
                        if (a < 0.0) {
                            totalmove = -1.0 / totalmove;
                        }
                        f = totalmove / dist;
                    }
                    ax += dx * f;
                    ay += dy * f;
                    az += dz * f;
                }
            }
        }

        double vx = ax * invN;
        double vy = ay * invN;
        double vz = az * invN;
        double totaldist = Math.sqrt(vx * vx + vy * vy + vz * vz);
        if (totaldist > maxmove) {
            double scale = maxmove / totaldist;
            vx *= scale;
            vy *= scale;
            vz *= scale;
        }
        mx[i] = (float) vx;
        my[i] = (float) vy;
        mz[i] = (float) vz;
    }

    private static void computeSliceWeighted(
            int start, int end, int n, boolean is2d,
            double minattract, int repvalpow, double repfac,
            int attvalpow, double attfactor, double maxmove,
            float[] weights,
            float[] px, float[] py, float[] pz,
            float[] mx, float[] my, float[] mz,
            int[] head, int[] peer, float[] att) {

        final double invN = 1.0 / n;
        for (int i = start; i < end; i++) {
            double wi = weights[i];
            double xi = px[i];
            double yi = py[i];
            double zi = is2d ? 0.0 : pz[i];
            double ax = -xi * minattract * wi;
            double ay = -yi * minattract * wi;
            double az = is2d ? 0.0 : (-zi * minattract * wi);

            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                double wj = weights[j];
                double dx = px[j] - xi;
                double dy = py[j] - yi;
                double dz = is2d ? 0.0 : (pz[j] - zi);
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 == 0.0) {
                    Random r = ClusterMethods.rand;
                    ax += repfac * (r.nextDouble() - 0.5) * 0.001 * wj;
                    ay += repfac * (r.nextDouble() - 0.5) * 0.001 * wj;
                    if (!is2d) {
                        az += repfac * (r.nextDouble() - 0.5) * 0.001 * wj;
                    }
                } else if (repvalpow == 1) {
                    double inv = (repfac / d2) * wj;
                    ax -= dx * inv;
                    ay -= dy * inv;
                    if (!is2d) {
                        az -= dz * inv;
                    }
                } else if (repvalpow == 2) {
                    double inv = (repfac / (d2 * Math.sqrt(d2))) * wj;
                    ax -= dx * inv;
                    ay -= dy * inv;
                    if (!is2d) {
                        az -= dz * inv;
                    }
                } else if (repvalpow == 3) {
                    double inv = (repfac / (d2 * d2)) * wj;
                    ax -= dx * inv;
                    ay -= dy * inv;
                    if (!is2d) {
                        az -= dz * inv;
                    }
                } else {
                    double dist = Math.sqrt(d2);
                    double totalmove = repfac / powInt(dist, repvalpow);
                    double inv = (totalmove / dist) * wj;
                    ax -= dx * inv;
                    ay -= dy * inv;
                    if (!is2d) {
                        az -= dz * inv;
                    }
                }
            }

            int eStart = head[i];
            int eEnd = head[i + 1];
            for (int e = eStart; e < eEnd; e++) {
                int p = peer[e];
                double wj = weights[p];
                double a = att[e];
                double dx = px[p] - xi;
                double dy = py[p] - yi;
                double dz = is2d ? 0.0 : (pz[p] - zi);
                if (attvalpow == 1) {
                    if (a >= 0.0) {
                        double f = a * attfactor * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    } else {
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 != 0.0) {
                            double f = (-1.0 / (d2 * a * attfactor)) * wj;
                            ax += dx * f;
                            ay += dy * f;
                            if (!is2d) az += dz * f;
                        }
                    }
                } else if (attvalpow == 2) {
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (a >= 0.0) {
                        double f = a * attfactor * Math.sqrt(d2) * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    } else if (d2 != 0.0) {
                        double f = (-1.0 / (a * attfactor * d2 * Math.sqrt(d2))) * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    }
                } else if (attvalpow == 3) {
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (a >= 0.0) {
                        double f = a * attfactor * d2 * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    } else if (d2 != 0.0) {
                        double f = (-1.0 / (a * attfactor * d2 * d2)) * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    }
                } else {
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 != 0.0) {
                        double dist = Math.sqrt(d2);
                        double totalmove = a * attfactor * powInt(dist, attvalpow);
                        if (a < 0.0) totalmove = -1.0 / totalmove;
                        double f = (totalmove / dist) * wj;
                        ax += dx * f;
                        ay += dy * f;
                        if (!is2d) az += dz * f;
                    }
                }
            }

            double vx = ax * invN;
            double vy = ay * invN;
            double vz = is2d ? 0.0 : (az * invN);
            double totaldist = Math.sqrt(vx * vx + vy * vy + vz * vz);
            if (totaldist > maxmove) {
                double scale = maxmove / totaldist;
                vx *= scale;
                vy *= scale;
                vz *= scale;
            }
            mx[i] = (float) vx;
            my[i] = (float) vy;
            mz[i] = is2d ? 0.0f : (float) vz;
        }
    }

    private static void computeTriangularRepulsionUnweighted(
            int n, boolean is2d, double minattract, int repvalpow, double repfac,
            float[] px, float[] py, float[] pz,
            float[] mx, float[] my, float[] mz) {

        final Random r = ClusterMethods.rand;
        if (is2d) {
            for (int i = n - 1; i >= 0; i--) {
                double xi = px[i];
                double yi = py[i];
                double mxi = mx[i] - xi * minattract;
                double myi = my[i] - yi * minattract;
                for (int j = i + 1; j < n; j++) {
                    double dx = px[j] - xi;
                    double dy = py[j] - yi;
                    double d2 = dx * dx + dy * dy;
                    if (d2 == 0.0) {
                        mxi += repfac * (r.nextDouble() - 0.5) * 0.001;
                        myi += repfac * (r.nextDouble() - 0.5) * 0.001;
                        mx[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                    } else if (repvalpow == 1) {
                        double inv = repfac / d2;
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        mxi += fx;
                        myi += fy;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                    } else if (repvalpow == 2) {
                        double inv = repfac / (d2 * Math.sqrt(d2));
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        mxi += fx;
                        myi += fy;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                    } else if (repvalpow == 3) {
                        double inv = repfac / (d2 * d2);
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        mxi += fx;
                        myi += fy;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                    } else {
                        double dist = Math.sqrt(d2);
                        double totalmove = repfac / powInt(dist, repvalpow);
                        double fx = (-dx / dist) * totalmove;
                        double fy = (-dy / dist) * totalmove;
                        mxi += fx;
                        myi += fy;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                    }
                }
                mx[i] = (float) mxi;
                my[i] = (float) myi;
            }
        } else {
            for (int i = n - 1; i >= 0; i--) {
                double xi = px[i];
                double yi = py[i];
                double zi = pz[i];
                double mxi = mx[i] - xi * minattract;
                double myi = my[i] - yi * minattract;
                double mzi = mz[i] - zi * minattract;
                for (int j = i + 1; j < n; j++) {
                    double dx = px[j] - xi;
                    double dy = py[j] - yi;
                    double dz = pz[j] - zi;
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 == 0.0) {
                        mxi += repfac * (r.nextDouble() - 0.5) * 0.001;
                        myi += repfac * (r.nextDouble() - 0.5) * 0.001;
                        mzi += repfac * (r.nextDouble() - 0.5) * 0.001;
                        mx[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        mz[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                    } else if (repvalpow == 1) {
                        double inv = repfac / d2;
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        double fz = -dz * inv;
                        mxi += fx;
                        myi += fy;
                        mzi += fz;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                        mz[j] -= (float) fz;
                    } else if (repvalpow == 2) {
                        double inv = repfac / (d2 * Math.sqrt(d2));
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        double fz = -dz * inv;
                        mxi += fx;
                        myi += fy;
                        mzi += fz;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                        mz[j] -= (float) fz;
                    } else if (repvalpow == 3) {
                        double inv = repfac / (d2 * d2);
                        double fx = -dx * inv;
                        double fy = -dy * inv;
                        double fz = -dz * inv;
                        mxi += fx;
                        myi += fy;
                        mzi += fz;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                        mz[j] -= (float) fz;
                    } else {
                        double dist = Math.sqrt(d2);
                        double totalmove = repfac / powInt(dist, repvalpow);
                        double fx = (-dx / dist) * totalmove;
                        double fy = (-dy / dist) * totalmove;
                        double fz = (-dz / dist) * totalmove;
                        mxi += fx;
                        myi += fy;
                        mzi += fz;
                        mx[j] -= (float) fx;
                        my[j] -= (float) fy;
                        mz[j] -= (float) fz;
                    }
                }
                mx[i] = (float) mxi;
                my[i] = (float) myi;
                mz[i] = (float) mzi;
            }
        }
    }

    private void accumulateAttractionFlatUnweighted(boolean is2d, int attvalpow, double attfactor,
            float[] px, float[] py, float[] pz, float[] mx, float[] my, float[] mz) {
        final int len = edgeCount;
        final int[] qs = this.attQuery;
        final int[] hs = this.attHit;
        final float[] vals = this.attVal;

        if (is2d) {
            for (int e = len - 1; e >= 0; e--) {
                int q = qs[e];
                int h = hs[e];
                double a = vals[e];
                double dx = px[h] - px[q];
                double dy = py[h] - py[q];
                double fx, fy;
                if (attvalpow == 1 && a >= 0.0) {
                    double f = a * attfactor;
                    fx = dx * f;
                    fy = dy * f;
                } else if (attvalpow == 2 && a >= 0.0) {
                    double f = a * attfactor * Math.sqrt(dx * dx + dy * dy);
                    fx = dx * f;
                    fy = dy * f;
                } else if (attvalpow == 3 && a >= 0.0) {
                    double f = a * attfactor * (dx * dx + dy * dy);
                    fx = dx * f;
                    fy = dy * f;
                } else {
                    double d2 = dx * dx + dy * dy;
                    if (d2 == 0.0) continue;
                    double dist = Math.sqrt(d2);
                    double totalmove = a * attfactor * powInt(dist, attvalpow);
                    if (a < 0.0) totalmove = -1.0 / totalmove;
                    double f = totalmove / dist;
                    fx = dx * f;
                    fy = dy * f;
                }
                mx[q] += (float) fx;
                my[q] += (float) fy;
                mx[h] -= (float) fx;
                my[h] -= (float) fy;
            }
        } else {
            for (int e = len - 1; e >= 0; e--) {
                int q = qs[e];
                int h = hs[e];
                double a = vals[e];
                double dx = px[h] - px[q];
                double dy = py[h] - py[q];
                double dz = pz[h] - pz[q];
                double fx, fy, fz;
                if (attvalpow == 1 && a >= 0.0) {
                    double f = a * attfactor;
                    fx = dx * f;
                    fy = dy * f;
                    fz = dz * f;
                } else if (attvalpow == 2 && a >= 0.0) {
                    double f = a * attfactor * Math.sqrt(dx * dx + dy * dy + dz * dz);
                    fx = dx * f;
                    fy = dy * f;
                    fz = dz * f;
                } else if (attvalpow == 3 && a >= 0.0) {
                    double f = a * attfactor * (dx * dx + dy * dy + dz * dz);
                    fx = dx * f;
                    fy = dy * f;
                    fz = dz * f;
                } else {
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 == 0.0) continue;
                    double dist = Math.sqrt(d2);
                    double totalmove = a * attfactor * powInt(dist, attvalpow);
                    if (a < 0.0) totalmove = -1.0 / totalmove;
                    double f = totalmove / dist;
                    fx = dx * f;
                    fy = dy * f;
                    fz = dz * f;
                }
                mx[q] += (float) fx;
                my[q] += (float) fy;
                mz[q] += (float) fz;
                mx[h] -= (float) fx;
                my[h] -= (float) fy;
                mz[h] -= (float) fz;
            }
        }
    }

    private static void computeTriangularRepulsionWeighted(
            int n, boolean is2d, double minattract, int repvalpow, double repfac, float[] weights,
            float[] px, float[] py, float[] pz, float[] mx, float[] my, float[] mz) {
        final Random r = ClusterMethods.rand;
        if (is2d) {
            for (int i = n - 1; i >= 0; i--) {
                float w1 = weights[i];
                double xi = px[i];
                double yi = py[i];
                mx[i] -= (float) (xi * minattract * w1);
                my[i] -= (float) (yi * minattract * w1);
                for (int j = i + 1; j < n; j++) {
                    float w2 = weights[j];
                    double dx = px[j] - xi;
                    double dy = py[j] - yi;
                    if (dx == 0.0 && dy == 0.0) {
                        mx[i] += (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[i] += (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        mx[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                    } else {
                        double dist = Math.sqrt(dx * dx + dy * dy);
                        double totalmove = repfac / powInt(dist, repvalpow);
                        double ux = -dx / dist;
                        double uy = -dy / dist;
                        mx[i] += (float) (ux * totalmove * w2);
                        my[i] += (float) (uy * totalmove * w2);
                        mx[j] -= (float) (ux * totalmove * w1);
                        my[j] -= (float) (uy * totalmove * w1);
                    }
                }
            }
        } else {
            for (int i = n - 1; i >= 0; i--) {
                float w1 = weights[i];
                double xi = px[i];
                double yi = py[i];
                double zi = pz[i];
                mx[i] -= (float) (xi * minattract * w1);
                my[i] -= (float) (yi * minattract * w1);
                mz[i] -= (float) (zi * minattract * w1);
                for (int j = i + 1; j < n; j++) {
                    float w2 = weights[j];
                    double dx = px[j] - xi;
                    double dy = py[j] - yi;
                    double dz = pz[j] - zi;
                    if (dx == 0.0 && dy == 0.0 && dz == 0.0) {
                        mx[i] += (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[i] += (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        mz[i] += (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        mx[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        my[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                        mz[j] -= (float) (repfac * (r.nextDouble() - 0.5) * 0.001);
                    } else {
                        double dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
                        double totalmove = repfac / powInt(dist, repvalpow);
                        double ux = -dx / dist;
                        double uy = -dy / dist;
                        double uz = -dz / dist;
                        mx[i] += (float) (ux * totalmove * w2);
                        my[i] += (float) (uy * totalmove * w2);
                        mz[i] += (float) (uz * totalmove * w2);
                        mx[j] -= (float) (ux * totalmove * w1);
                        my[j] -= (float) (uy * totalmove * w1);
                        mz[j] -= (float) (uz * totalmove * w1);
                    }
                }
            }
        }
    }

    private void accumulateAttractionFlatWeighted(boolean is2d, int attvalpow, double attfactor, float[] weights,
            float[] px, float[] py, float[] pz, float[] mx, float[] my, float[] mz) {
        final int len = edgeCount;
        final int[] qs = this.attQuery;
        final int[] hs = this.attHit;
        final float[] vals = this.attVal;

        if (is2d) {
            for (int e = len - 1; e >= 0; e--) {
                int q = qs[e];
                int h = hs[e];
                double a = vals[e];
                double dx = px[h] - px[q];
                double dy = py[h] - py[q];
                double dz = pz[h] - pz[q];
                double dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
                if (dist == 0.0) continue;
                double totalmove = a * attfactor * Math.pow(dist, attvalpow);
                if (a < 0.0) totalmove = -1.0 / totalmove;
                double fx = (dx / dist) * totalmove;
                double fy = (dy / dist) * totalmove;
                float w1 = weights[q];
                float w2 = weights[h];
                mx[q] += (float) (fx * w2);
                my[q] += (float) (fy * w2);
                mx[h] -= (float) (fx * w1);
                my[h] -= (float) (fy * w1);
            }
        } else {
            // Preserves legacy ClusterMethods 3D weighted behavior
            for (int e = len - 1; e >= 0; e--) {
                int q = qs[e];
                int h = hs[e];
                float w1 = weights[h];
                float w2 = weights[h];
                double a = vals[e];
                double dx = px[h] - px[q];
                double dy = py[h] - py[q];
                double dz = pz[h] - pz[q];
                double dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
                if (dist == 0.0) continue;
                double totalmove = powInt(dist, attvalpow) * a * attfactor;
                if (a < 0.0) totalmove = -1.0 / totalmove;
                double fx = (dx / dist) * totalmove;
                double fy = (dy / dist) * totalmove;
                double fz = (dz / dist) * totalmove;
                mx[q] += (float) (fx * w2);
                my[q] += (float) (fy * w2);
                mz[q] += (float) (fz * w2);
                mx[h] -= (float) (fx * w1);
                my[h] -= (float) (fy * w1);
                mz[h] -= (float) (fz * w1);
            }
        }
    }

    private static void normalizeAndClamp(int start, int end, int n, boolean is2d, float maxmove,
            float[] mx, float[] my, float[] mz) {
        final double invN = 1.0 / n;
        if (is2d) {
            for (int i = start; i < end; i++) {
                double vx = mx[i] * invN;
                double vy = my[i] * invN;
                double d = Math.sqrt(vx * vx + vy * vy);
                if (d > maxmove) {
                    double s = maxmove / d;
                    vx *= s;
                    vy *= s;
                }
                mx[i] = (float) vx;
                my[i] = (float) vy;
                mz[i] = 0.0f;
            }
        } else {
            for (int i = start; i < end; i++) {
                double vx = mx[i] * invN;
                double vy = my[i] * invN;
                double vz = mz[i] * invN;
                double d = Math.sqrt(vx * vx + vy * vy + vz * vz);
                if (d > maxmove) {
                    double s = maxmove / d;
                    vx *= s;
                    vy *= s;
                    vz *= s;
                }
                mx[i] = (float) vx;
                my[i] = (float) vy;
                mz[i] = (float) vz;
            }
        }
    }

    private void computeSelectedOnly(ClusterData data, int n, int cpu, boolean is2d, double minattract, int repvalpow,
            float repfactor, int attvalpow, float attfactor, float maxmove, float[] weights) {

        final int[] sel = data.selectedSequencesIndicesStableCopy;
        if (sel == null || sel.length == 0) {
            return;
        }

        final float[] px = this.posX;
        final float[] py = this.posY;
        final float[] pz = this.posZ;
        final float[] mx = this.moveX;
        final float[] my = this.moveY;
        final float[] mz = this.moveZ;
        final int[] head = this.adjHead;
        final int[] peer = this.adjPeer;
        final float[] att = this.adjAtt;

        final int selLen = sel.length;
        final int effectiveCpu = Math.min(Math.max(1, cpu), selLen);

        if (effectiveCpu > 1 && selLen >= 4) {
            PersistentPool pool = getPool(effectiveCpu);
            pool.execute((workerId, totalWorkers) -> {
                int chunk = selLen / totalWorkers;
                int kStart = workerId * chunk;
                int kEnd = (workerId == totalWorkers - 1) ? selLen : (kStart + chunk);
                if (weights == null) {
                    for (int k = kStart; k < kEnd; k++) {
                        int i = sel[k];
                        computeSliceUnweighted(i, i + 1, n, is2d, minattract, repvalpow, repfactor,
                                attvalpow, attfactor, maxmove, px, py, pz, mx, my, mz, head, peer, att);
                    }
                } else {
                    for (int k = kStart; k < kEnd; k++) {
                        int i = sel[k];
                        computeSliceWeighted(i, i + 1, n, is2d, minattract, repvalpow, repfactor,
                                attvalpow, attfactor, maxmove, weights, px, py, pz, mx, my, mz, head, peer, att);
                    }
                }
            });
            return;
        }

        if (weights == null) {
            for (int k = 0; k < selLen; k++) {
                int i = sel[k];
                computeSliceUnweighted(i, i + 1, n, is2d, minattract, repvalpow, repfactor,
                        attvalpow, attfactor, maxmove, px, py, pz, mx, my, mz, head, peer, att);
            }
        } else {
            for (int k = 0; k < selLen; k++) {
                int i = sel[k];
                computeSliceWeighted(i, i + 1, n, is2d, minattract, repvalpow, repfactor,
                        attvalpow, attfactor, maxmove, weights, px, py, pz, mx, my, mz, head, peer, att);
            }
        }
    }

    private static double[] fallbackRepulsion2d(int i, int n, double xi, double yi,
            double minattract, int repvalpow, double repfac, float[] px, float[] py) {
        double ax = -xi * minattract;
        double ay = -yi * minattract;
        Random r = ClusterMethods.rand;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            double dx = px[j] - xi;
            double dy = py[j] - yi;
            double d2 = dx * dx + dy * dy;
            if (d2 == 0.0) {
                ax += repfac * (r.nextDouble() - 0.5) * 0.001;
                ay += repfac * (r.nextDouble() - 0.5) * 0.001;
            } else if (repvalpow == 1) {
                double inv = repfac / d2;
                ax -= dx * inv;
                ay -= dy * inv;
            } else if (repvalpow == 2) {
                double inv = repfac / (d2 * Math.sqrt(d2));
                ax -= dx * inv;
                ay -= dy * inv;
            } else if (repvalpow == 3) {
                double inv = repfac / (d2 * d2);
                ax -= dx * inv;
                ay -= dy * inv;
            } else {
                double dist = Math.sqrt(d2);
                double totalmove = repfac / powInt(dist, repvalpow);
                ax += (-dx / dist) * totalmove;
                ay += (-dy / dist) * totalmove;
            }
        }
        return new double[] { ax, ay };
    }

    private static double[] fallbackRepulsion3d(int i, int n, double xi, double yi, double zi,
            double minattract, int repvalpow, double repfac, float[] px, float[] py, float[] pz) {
        double ax = -xi * minattract;
        double ay = -yi * minattract;
        double az = -zi * minattract;
        Random r = ClusterMethods.rand;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            double dx = px[j] - xi;
            double dy = py[j] - yi;
            double dz = pz[j] - zi;
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 == 0.0) {
                ax += repfac * (r.nextDouble() - 0.5) * 0.001;
                ay += repfac * (r.nextDouble() - 0.5) * 0.001;
                az += repfac * (r.nextDouble() - 0.5) * 0.001;
            } else if (repvalpow == 1) {
                double inv = repfac / d2;
                ax -= dx * inv;
                ay -= dy * inv;
                az -= dz * inv;
            } else if (repvalpow == 2) {
                double inv = repfac / (d2 * Math.sqrt(d2));
                ax -= dx * inv;
                ay -= dy * inv;
                az -= dz * inv;
            } else if (repvalpow == 3) {
                double inv = repfac / (d2 * d2);
                ax -= dx * inv;
                ay -= dy * inv;
                az -= dz * inv;
            } else {
                double dist = Math.sqrt(d2);
                double totalmove = repfac / powInt(dist, repvalpow);
                ax += (-dx / dist) * totalmove;
                ay += (-dy / dist) * totalmove;
                az += (-dz / dist) * totalmove;
            }
        }
        return new double[] { ax, ay, az };
    }

    private static double powInt(double base, int exp) {
        if (exp == 1) return base;
        if (exp == 2) return base * base;
        if (exp == 3) return base * base * base;
        if (exp == 0) return 1.0;
        if (exp < 0) return Math.pow(base, exp);
        double res = 1.0;
        for (int r = 0; r < exp; r++) {
            res *= base;
        }
        return res;
    }

    @FunctionalInterface
    private interface SliceTask {
        void runSlice(int workerId, int totalWorkers);
    }

    /**
     * Persistent daemon worker pool with an adaptive spin-then-park barrier.
     * Caller executes slice 0 directly; {@code cpu - 1} daemon threads execute slices {@code 1..cpu-1}.
     */
    private static final class PersistentPool {
        private final int totalThreads;
        private final Worker[] workers;
        private final AtomicInteger remaining = new AtomicInteger(0);
        private volatile SliceTask currentTask;
        private volatile long epoch = 0;
        private volatile Thread coordinator;
        private volatile boolean shutdown = false;

        PersistentPool(int totalThreads) {
            this.totalThreads = totalThreads;
            this.workers = new Worker[Math.max(0, totalThreads - 1)];
            for (int w = 0; w < workers.length; w++) {
                workers[w] = new Worker(w + 1);
                workers[w].start();
            }
        }

        synchronized void execute(SliceTask task) {
            this.currentTask = task;
            this.coordinator = Thread.currentThread();
            this.remaining.set(workers.length);
            this.epoch = this.epoch + 1;

            for (int w = 0; w < workers.length; w++) {
                if (workers[w].parked) {
                    LockSupport.unpark(workers[w]);
                }
            }

            task.runSlice(0, totalThreads);

            int spin = 0;
            while (remaining.get() > 0) {
                if (spin < 65536) {
                    onSpinWaitHint();
                    spin++;
                } else {
                    LockSupport.park();
                }
            }
            this.currentTask = null;
        }

        private static final java.lang.invoke.MethodHandle ON_SPIN_WAIT = resolveOnSpinWait();

        private static java.lang.invoke.MethodHandle resolveOnSpinWait() {
            try {
                return java.lang.invoke.MethodHandles.publicLookup().findStatic(
                        Thread.class, "onSpinWait", java.lang.invoke.MethodType.methodType(void.class));
            } catch (Throwable ignored) {
                return null;
            }
        }

        private static void onSpinWaitHint() {
            if (ON_SPIN_WAIT != null) {
                try {
                    ON_SPIN_WAIT.invokeExact();
                } catch (Throwable ignored) {
                }
            }
        }

        void shutdown() {
            shutdown = true;
            epoch = epoch + 1;
            for (Worker w : workers) {
                LockSupport.unpark(w);
            }
        }

        private final class Worker extends Thread {
            private final int workerId;
            volatile boolean parked = false;

            Worker(int workerId) {
                super("FR-Worker-" + workerId);
                setDaemon(true);
                this.workerId = workerId;
            }

            @Override
            public void run() {
                long seenEpoch = 0;
                while (!shutdown) {
                    int spin = 0;
                    while (epoch == seenEpoch && !shutdown) {
                        if (spin < 65536) {
                            onSpinWaitHint();
                            spin++;
                        } else {
                            parked = true;
                            if (epoch == seenEpoch && !shutdown) {
                                LockSupport.park();
                            }
                            parked = false;
                        }
                    }
                    if (shutdown) {
                        break;
                    }
                    seenEpoch = epoch;
                    SliceTask task = currentTask;
                    if (task != null) {
                        task.runSlice(workerId, totalThreads);
                    }
                    if (remaining.decrementAndGet() == 0) {
                        LockSupport.unpark(coordinator);
                    }
                }
            }
        }
    }
}
