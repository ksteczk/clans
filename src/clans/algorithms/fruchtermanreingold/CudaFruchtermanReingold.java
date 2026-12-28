package clans.algorithms.fruchtermanreingold;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Locale;

import clans.model.proteins.MinimalAttractionValue;

/**
 * JNI bridge and VRAM buffer manager for optional CUDA acceleration of the
 * Fruchterman-Reingold force-directed layout engine.
 */
public final class CudaFruchtermanReingold implements AutoCloseable {

    private static volatile boolean initialized = false;
    private static volatile boolean libraryLoaded = false;
    private static volatile boolean gpuAvailable = false;
    private static volatile String diagnosticMessage = "CUDA backend not initialized";
    private static volatile String deviceName = null;

    private static final Object INIT_LOCK = new Object();

    private final NativeState nativeState;

    // Topology / weight cache identity so static CSR stays resident in VRAM across rounds/batches
    private MinimalAttractionValue[] uploadedEdgeRef = null;
    private int uploadedEdgeLen = -1;
    private int uploadedN = -1;
    private float[] uploadedWeightsRef = null;
    private int uploadedAnchorVersion = -1;

    private static final class NativeState implements Runnable {
        long handle;

        NativeState(long handle) {
            this.handle = handle;
        }

        @Override
        public synchronized void run() {
            if (handle != 0L) {
                long h = handle;
                handle = 0L;
                try {
                    nativeDestroy(h);
                } catch (Throwable ignored) {
                    // Best-effort native cleanup during shutdown/GC
                }
            }
        }
    }

    private CudaFruchtermanReingold(long handle) {
        this.nativeState = new NativeState(handle);
    }

    private static void ensureInitialized() {
        if (initialized) {
            return;
        }
        synchronized (INIT_LOCK) {
            if (initialized) {
                return;
            }
            String loadError = loadNativeLibrary();
            if (loadError != null) {
                libraryLoaded = false;
                gpuAvailable = false;
                diagnosticMessage = loadError;
                initialized = true;
                return;
            }
            libraryLoaded = true;
            try {
                String name = nativeGetDeviceName();
                if (name == null || name.trim().isEmpty()) {
                    gpuAvailable = false;
                    diagnosticMessage = "libclans_cuda loaded, but no CUDA-capable NVIDIA GPU was detected";
                } else {
                    deviceName = name;
                    gpuAvailable = true;
                    diagnosticMessage = "CUDA device ready: " + name;
                }
            } catch (Throwable t) {
                gpuAvailable = false;
                diagnosticMessage = "CUDA device initialization failed: " + t.getMessage();
            }
            initialized = true;
        }
    }

    private static String loadNativeLibrary() {
        try {
            System.loadLibrary("clans_cuda");
            return null;
        } catch (UnsatisfiedLinkError systemErr) {
            String resourcePath = resolveBundledResourcePath();
            if (resourcePath == null) {
                return "Unsupported platform for bundled CUDA library ("
                        + System.getProperty("os.name") + "/" + System.getProperty("os.arch")
                        + "): " + systemErr.getMessage();
            }
            try (InputStream in = CudaFruchtermanReingold.class.getResourceAsStream(resourcePath)) {
                if (in == null) {
                    return "Native library 'clans_cuda' not found on java.library.path or in JAR resource "
                            + resourcePath;
                }
                String suffix = resourcePath.endsWith(".dll") ? ".dll" : ".so";
                Path tmp = Files.createTempFile("clans_cuda_", suffix);
                tmp.toFile().deleteOnExit();
                Files.copy(in, tmp, StandardCopyOption.REPLACE_EXISTING);
                System.load(tmp.toAbsolutePath().toString());
                return null;
            } catch (IOException | UnsatisfiedLinkError e) {
                return "Failed to load bundled CUDA library " + resourcePath + ": " + e.getMessage();
            }
        }
    }

    static String resolveBundledResourcePath() {
        String os = System.getProperty("os.name", "").toLowerCase(Locale.ROOT);
        String arch = System.getProperty("os.arch", "").toLowerCase(Locale.ROOT);
        String normArch = (arch.equals("amd64") || arch.equals("x86_64")) ? "x86_64" : arch;
        if (os.contains("linux")) {
            return "/native/linux-" + normArch + "/libclans_cuda.so";
        }
        if (os.contains("win")) {
            return "/native/windows-" + normArch + "/clans_cuda.dll";
        }
        return null;
    }

    /**
     * Returns {@code true} if the native CUDA library loaded cleanly and a CUDA-capable GPU is present.
     */
    public static boolean isAvailable() {
        ensureInitialized();
        return libraryLoaded && gpuAvailable;
    }

    /**
     * Returns a human-readable status or error message describing CUDA availability.
     */
    public static String getDiagnosticMessage() {
        ensureInitialized();
        return diagnosticMessage;
    }

    /**
     * Returns the detected CUDA device name, or {@code null} when unavailable.
     */
    public static String getDeviceName() {
        ensureInitialized();
        return deviceName;
    }

    /**
     * Creates a new native CUDA context owning persistent device buffers.
     */
    public static CudaFruchtermanReingold create() {
        ensureInitialized();
        if (!gpuAvailable) {
            throw new IllegalStateException(diagnosticMessage);
        }
        long handle = nativeCreate();
        if (handle == 0L) {
            throw new IllegalStateException("nativeCreate returned null handle");
        }
        return new CudaFruchtermanReingold(handle);
    }

    /**
     * Executes {@code rounds} Fruchterman-Reingold iterations strictly inside GPU VRAM and returns updated
     * {@code currcool}. Only changed CSR topology/weights and per-batch initial/final state cross PCIe.
     */
    public synchronized double runBatch(
            int n, int rounds, boolean is2d, boolean useMomentum, boolean moveOnlySelected,
            LayoutEngineType layoutEngine, int firstRoundNumber,
            MinimalAttractionValue[] edgeRef, int edgeLen,
            int[] adjHead, int[] adjPeer, float[] adjAtt, int dirEdges,
            int[] anchorIdx, float[] anchorDist, int anchorsPerNode, int anchorVersion,
            float[] weights, byte[] selectedMask,
            float[] posX, float[] posY, float[] posZ,
            float[] moveX, float[] moveY, float[] moveZ,
            float[] lastMoveX, float[] lastMoveY, float[] lastMoveZ,
            double currcool, double cooling, float minattract, int repvalpow, float repfactor,
            int attvalpow, float attfactor, float maxmove, float dampening) {

        long handle = nativeState.handle;
        if (handle == 0L) {
            throw new IllegalStateException("CudaFruchtermanReingold context is closed");
        }
        if (n <= 0 || rounds <= 0) {
            return currcool;
        }

        boolean needGraphUpload = (uploadedN != n)
                || (uploadedEdgeRef != edgeRef)
                || (uploadedEdgeLen != edgeLen)
                || (uploadedWeightsRef != weights);

        if (needGraphUpload) {
            nativeUploadGraph(handle, n, dirEdges, adjHead, adjPeer, adjAtt, weights);
            uploadedN = n;
            uploadedEdgeRef = edgeRef;
            uploadedEdgeLen = edgeLen;
            uploadedWeightsRef = weights;
        }

        LayoutEngineType resolvedEngine = (layoutEngine != null)
                ? layoutEngine
                : LayoutEngineType.FRUCHTERMAN_REINGOLD;

        if (resolvedEngine == LayoutEngineType.GRAPH_ANCHORMAP
                && anchorIdx != null && anchorDist != null && anchorsPerNode > 0
                && uploadedAnchorVersion != anchorVersion) {
            nativeUploadAnchors(handle, n, anchorsPerNode, anchorIdx, anchorDist);
            uploadedAnchorVersion = anchorVersion;
        }

        nativeUploadState(handle, n, posX, posY, posZ, lastMoveX, lastMoveY, lastMoveZ,
                useMomentum, moveOnlySelected, selectedMask);

        double updatedCool = nativeRunBatch(
                handle, n, rounds, is2d, useMomentum, weights != null, moveOnlySelected,
                resolvedEngine.getId(), firstRoundNumber, dirEdges, anchorsPerNode,
                currcool, cooling, minattract, repvalpow, repfactor, attvalpow, attfactor, maxmove, dampening);

        nativeDownloadState(handle, n, posX, posY, posZ, moveX, moveY, moveZ,
                lastMoveX, lastMoveY, lastMoveZ, useMomentum);

        return updatedCool;
    }

    @Override
    public void close() {
        nativeState.run();
    }

    @SuppressWarnings("deprecation")
    @Override
    protected void finalize() throws Throwable {
        try {
            close();
        } finally {
            super.finalize();
        }
    }

    private static native String nativeGetDeviceName();

    private static native long nativeCreate();

    private static native void nativeDestroy(long handle);

    private static native void nativeUploadGraph(
            long handle, int n, int dirEdges, int[] adjHead, int[] adjPeer, float[] adjAtt, float[] weights);

    private static native void nativeUploadAnchors(
            long handle, int n, int anchorsPerNode, int[] anchorIdx, float[] anchorDist);

    private static native void nativeUploadState(
            long handle, int n,
            float[] posX, float[] posY, float[] posZ,
            float[] lastMoveX, float[] lastMoveY, float[] lastMoveZ,
            boolean useMomentum, boolean moveOnlySelected, byte[] selectedMask);

    private static native double nativeRunBatch(
            long handle, int n, int rounds,
            boolean is2d, boolean useMomentum, boolean hasWeights, boolean moveOnlySelected,
            int layoutEngine, int firstRoundNumber, int dirEdges, int anchorsPerNode,
            double currcool, double cooling,
            float minattract, int repvalpow, float repfactor,
            int attvalpow, float attfactor, float maxmove, float dampening);

    private static native void nativeDownloadState(
            long handle, int n,
            float[] posX, float[] posY, float[] posZ,
            float[] moveX, float[] moveY, float[] moveZ,
            float[] lastMoveX, float[] lastMoveY, float[] lastMoveZ,
            boolean useMomentum);
}
