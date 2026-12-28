#include <atomic>
#include <cuda_runtime.h>
#include <jni.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define TILE_SIZE 256
#define BLOCK_1D 256
#define ENGINE_FR 0
#define ENGINE_FA2 1
#define ENGINE_UMAP 2
#define ENGINE_TSNE 3
#define ENGINE_ANCHORMAP 4
#define UMAP_A 1.6f
#define UMAP_EPS 0.001f
#define UMAP_NEG_SAMPLES 64

#ifdef _WIN32
#define CLANS_JNI_EXPORT __declspec(dllexport)
#else
#define CLANS_JNI_EXPORT JNIEXPORT
#endif

static std::atomic<int> g_activeCudaContexts(0);

struct ClansCudaContext {
    cudaStream_t stream;
    int nodeCap;
    int csrHeadCap;
    int csrEdgeCap;
    float* d_px;
    float* d_py;
    float* d_pz;
    float* d_mx;
    float* d_my;
    float* d_mz;
    float* d_lmx;
    float* d_lmy;
    float* d_lmz;
    float* d_weights;
    unsigned char* d_selected;
    int* d_adjHead;
    int* d_adjPeer;
    float* d_adjAtt;
    int* d_anchorIdx;
    float* d_anchorDist;
    int anchorCap;
};

static void throwJavaException(JNIEnv* env, const char* className, const char* msg) {
    jclass exClass = env->FindClass(className);
    if (exClass != nullptr) {
        env->ThrowNew(exClass, msg);
    }
}

static bool checkCuda(JNIEnv* env, cudaError_t err, const char* what) {
    if (err == cudaSuccess) {
        return true;
    }
    char buf[512];
    snprintf(buf, sizeof(buf), "CUDA failure at %s: %s", what, cudaGetErrorString(err));
    throwJavaException(env, "java/lang/IllegalStateException", buf);
    return false;
}

static void freeNodeBuffers(ClansCudaContext* ctx) {
    if (ctx->d_px) { cudaFree(ctx->d_px); ctx->d_px = nullptr; }
    if (ctx->d_py) { cudaFree(ctx->d_py); ctx->d_py = nullptr; }
    if (ctx->d_pz) { cudaFree(ctx->d_pz); ctx->d_pz = nullptr; }
    if (ctx->d_mx) { cudaFree(ctx->d_mx); ctx->d_mx = nullptr; }
    if (ctx->d_my) { cudaFree(ctx->d_my); ctx->d_my = nullptr; }
    if (ctx->d_mz) { cudaFree(ctx->d_mz); ctx->d_mz = nullptr; }
    if (ctx->d_lmx) { cudaFree(ctx->d_lmx); ctx->d_lmx = nullptr; }
    if (ctx->d_lmy) { cudaFree(ctx->d_lmy); ctx->d_lmy = nullptr; }
    if (ctx->d_lmz) { cudaFree(ctx->d_lmz); ctx->d_lmz = nullptr; }
    if (ctx->d_weights) { cudaFree(ctx->d_weights); ctx->d_weights = nullptr; }
    if (ctx->d_selected) { cudaFree(ctx->d_selected); ctx->d_selected = nullptr; }
    ctx->nodeCap = 0;
}

static void freeCsrBuffers(ClansCudaContext* ctx) {
    if (ctx->d_adjHead) { cudaFree(ctx->d_adjHead); ctx->d_adjHead = nullptr; }
    if (ctx->d_adjPeer) { cudaFree(ctx->d_adjPeer); ctx->d_adjPeer = nullptr; }
    if (ctx->d_adjAtt) { cudaFree(ctx->d_adjAtt); ctx->d_adjAtt = nullptr; }
    ctx->csrHeadCap = 0;
    ctx->csrEdgeCap = 0;
}

static void freeAnchorBuffers(ClansCudaContext* ctx) {
    if (ctx->d_anchorIdx) { cudaFree(ctx->d_anchorIdx); ctx->d_anchorIdx = nullptr; }
    if (ctx->d_anchorDist) { cudaFree(ctx->d_anchorDist); ctx->d_anchorDist = nullptr; }
    ctx->anchorCap = 0;
}

__device__ __forceinline__ float powIntDevice(float base, int exp) {
    if (exp == 0) {
        return 1.0f;
    }
    if (exp == 1) {
        return base;
    }
    if (exp == 2) {
        return base * base;
    }
    if (exp < 0) {
        return powf(base, (float)exp);
    }
    float res = 1.0f;
    float cur = base;
    int e = exp;
    while (e > 0) {
        if (e & 1) {
            res *= cur;
        }
        e >>= 1;
        if (e > 0) {
            cur *= cur;
        }
    }
    return res;
}

__device__ __forceinline__ double powIntDeviceDouble(double base, int exp) {
    if (exp == 0) {
        return 1.0;
    }
    if (exp == 1) {
        return base;
    }
    if (exp == 2) {
        return base * base;
    }
    if (exp < 0) {
        return pow(base, (double)exp);
    }
    double res = 1.0;
    double cur = base;
    int e = exp;
    while (e > 0) {
        if (e & 1) {
            res *= cur;
        }
        e >>= 1;
        if (e > 0) {
            cur *= cur;
        }
    }
    return res;
}

template <bool USE_DOUBLE> struct AccumType { typedef float type; };
template <> struct AccumType<true> { typedef double type; };

/**
 * Kernel 1: Tiled O(N^2) repulsion in shared memory (tile size 256).
 * REP_MODE: 1 -> repvalpow==1 (1/d^2), 2 -> repvalpow==2 (rsqrt^3),
 *           3 -> repvalpow==3 (1/d^4, no sqrt), 0 -> double-precision fallback.
 */
template <bool IS_2D, int REP_MODE, bool HAS_WEIGHTS>
__global__ void repulsionKernel(
    int n,
    int repvalpow,
    float repfactor,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    typedef typename AccumType<REP_MODE == 0>::type AccumT;

    __shared__ float sx[TILE_SIZE];
    __shared__ float sy[TILE_SIZE];
    __shared__ float sz[TILE_SIZE];
    __shared__ float sw[TILE_SIZE];

    const int i = blockIdx.x * TILE_SIZE + threadIdx.x;
    const bool valid = (i < n);
    const bool active = valid && (!moveOnlySelected || selectedMask[i] != 0);

    const float xi = valid ? px[i] : 0.0f;
    const float yi = valid ? py[i] : 0.0f;
    const float zi = (!IS_2D && valid) ? pz[i] : 0.0f;

    AccumT ax = (AccumT)0.0;
    AccumT ay = (AccumT)0.0;
    AccumT az = (AccumT)0.0;

    for (int tileStart = 0; tileStart < n; tileStart += TILE_SIZE) {
        const int jLoad = tileStart + threadIdx.x;
        if (jLoad < n) {
            sx[threadIdx.x] = px[jLoad];
            sy[threadIdx.x] = py[jLoad];
            if (!IS_2D) {
                sz[threadIdx.x] = pz[jLoad];
            }
            if (HAS_WEIGHTS) {
                sw[threadIdx.x] = weights[jLoad];
            }
        }
        __syncthreads();

        if (active) {
            const int tileEnd = (n - tileStart < TILE_SIZE) ? (n - tileStart) : TILE_SIZE;
            for (int t = 0; t < tileEnd; ++t) {
                const int j = tileStart + t;
                if (j == i) {
                    continue;
                }
                const float dx = sx[t] - xi;
                const float dy = sy[t] - yi;
                const float dz = IS_2D ? 0.0f : (sz[t] - zi);
                const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
                const float wj = HAS_WEIGHTS ? sw[t] : 1.0f;

                if (d2 == 0.0f) {
                    // Deterministic zero-distance perturbation to prevent NaN/Inf.
                    const uint32_t h = ((uint32_t)i * 73856093u) ^ ((uint32_t)j * 19349663u) ^ 0x9e3779b9u;
                    const float rx = ((float)(h & 1023u) * (1.0f / 1024.0f) - 0.5f) * 0.001f * repfactor * wj;
                    const float ry = ((float)((h >> 10) & 1023u) * (1.0f / 1024.0f) - 0.5f) * 0.001f * repfactor * wj;
                    ax += rx;
                    ay += ry;
                    if (!IS_2D) {
                        const float rz = ((float)((h >> 20) & 1023u) * (1.0f / 1024.0f) - 0.5f) * 0.001f * repfactor * wj;
                        az += rz;
                    }
                } else {
                    if (REP_MODE == 1) {
                        const float inv = (repfactor * wj) / d2;
                        ax -= dx * inv;
                        ay -= dy * inv;
                        if (!IS_2D) {
                            az -= dz * inv;
                        }
                    } else if (REP_MODE == 2) {
                        const float invDist = rsqrtf(d2);
                        const float inv = (repfactor * wj) * invDist * invDist * invDist;
                        ax -= dx * inv;
                        ay -= dy * inv;
                        if (!IS_2D) {
                            az -= dz * inv;
                        }
                    } else if (REP_MODE == 3) {
                        const float inv = (repfactor * wj) / (d2 * d2);
                        ax -= dx * inv;
                        ay -= dy * inv;
                        if (!IS_2D) {
                            az -= dz * inv;
                        }
                    } else {
                        const double dxD = (double)sx[t] - (double)xi;
                        const double dyD = (double)sy[t] - (double)yi;
                        const double dzD = IS_2D ? 0.0 : ((double)sz[t] - (double)zi);
                        const double d2D = IS_2D ? (dxD * dxD + dyD * dyD) : (dxD * dxD + dyD * dyD + dzD * dzD);
                        double invD;
                        if (repvalpow > 0 && (repvalpow & 1) == 1) {
                            invD = ((double)repfactor * (double)wj) / powIntDeviceDouble(d2D, (repvalpow + 1) >> 1);
                        } else {
                            const double distD = sqrt(d2D);
                            invD = ((double)repfactor * (double)wj) / (powIntDeviceDouble(distD, repvalpow) * distD);
                        }
                        ax -= (AccumT)(dxD * invD);
                        ay -= (AccumT)(dyD * invD);
                        if (!IS_2D) {
                            az -= (AccumT)(dzD * invD);
                        }
                    }
                }
            }
        }
        __syncthreads();
    }

    if (valid) {
        if (active) {
            mx[i] = (float)ax;
            my[i] = (float)ay;
            mz[i] = IS_2D ? 0.0f : (float)az;
        } else {
            mx[i] = 0.0f;
            my[i] = 0.0f;
            mz[i] = 0.0f;
        }
    }
}

/**
 * Kernel 2: CSR edge attraction + origin attraction (-pos * minattract), 1 thread per node, lock-free.
 * ATT_MODE: 1 -> attvalpow==1, 2 -> attvalpow==2 (sqrtf, no pow/div),
 *           3 -> attvalpow==3 (d2, no sqrt/pow/div), 0 -> double-precision fallback.
 */
template <bool IS_2D, int ATT_MODE, bool HAS_WEIGHTS>
__global__ void attractionKernel(
    int n,
    float minattract,
    int attvalpow,
    float attfactor,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const int* __restrict__ adjHead,
    const int* __restrict__ adjPeer,
    const float* __restrict__ adjAtt,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    typedef typename AccumType<ATT_MODE == 0>::type AccumT;

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n) {
        return;
    }
    if (moveOnlySelected && selectedMask[i] == 0) {
        return;
    }

    const float xi = px[i];
    const float yi = py[i];
    const float zi = IS_2D ? 0.0f : pz[i];
    const float wi = HAS_WEIGHTS ? weights[i] : 1.0f;

    AccumT ax = (AccumT)mx[i] - (AccumT)xi * (AccumT)minattract * (AccumT)wi;
    AccumT ay = (AccumT)my[i] - (AccumT)yi * (AccumT)minattract * (AccumT)wi;
    AccumT az = IS_2D ? (AccumT)0.0 : ((AccumT)mz[i] - (AccumT)zi * (AccumT)minattract * (AccumT)wi);

    const int eStart = adjHead[i];
    const int eEnd = adjHead[i + 1];
    for (int e = eStart; e < eEnd; ++e) {
        const int p = adjPeer[e];
        const float a = adjAtt[e];
        const float wj = HAS_WEIGHTS ? weights[p] : 1.0f;
        const float dx = px[p] - xi;
        const float dy = py[p] - yi;
        const float dz = IS_2D ? 0.0f : (pz[p] - zi);

        if (ATT_MODE == 1) {
            if (a >= 0.0f) {
                const float f = a * attfactor * wj;
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) {
                    az += dz * f;
                }
            } else {
                const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
                if (d2 != 0.0f) {
                    const float f = (-wj) / (d2 * a * attfactor);
                    ax += dx * f;
                    ay += dy * f;
                    if (!IS_2D) {
                        az += dz * f;
                    }
                }
            }
        } else if (ATT_MODE == 2) {
            const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
            if (a >= 0.0f) {
                const float f = a * attfactor * sqrtf(d2) * wj;
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) {
                    az += dz * f;
                }
            } else if (d2 != 0.0f) {
                const float r = rsqrtf(d2);
                const float f = (-wj * r * r * r) / (a * attfactor);
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) {
                    az += dz * f;
                }
            }
        } else if (ATT_MODE == 3) {
            const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
            if (a >= 0.0f) {
                const float f = a * attfactor * d2 * wj;
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) {
                    az += dz * f;
                }
            } else if (d2 != 0.0f) {
                const float f = (-wj) / (a * attfactor * d2 * d2);
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) {
                    az += dz * f;
                }
            }
        } else {
            const double dxD = (double)px[p] - (double)xi;
            const double dyD = (double)py[p] - (double)yi;
            const double dzD = IS_2D ? 0.0 : ((double)pz[p] - (double)zi);
            const double d2D = IS_2D ? (dxD * dxD + dyD * dyD) : (dxD * dxD + dyD * dyD + dzD * dzD);
            if (d2D != 0.0) {
                double fD;
                if (a >= 0.0f && attvalpow >= 1) {
                    if ((attvalpow & 1) == 1) {
                        fD = (double)a * (double)attfactor * powIntDeviceDouble(d2D, (attvalpow - 1) >> 1) * (double)wj;
                    } else {
                        fD = (double)a * (double)attfactor * sqrt(d2D) * powIntDeviceDouble(d2D, (attvalpow - 2) >> 1) * (double)wj;
                    }
                } else {
                    const double distD = sqrt(d2D);
                    double totalmove = (double)a * (double)attfactor * powIntDeviceDouble(distD, attvalpow);
                    if (a < 0.0f) {
                        totalmove = -1.0 / totalmove;
                    }
                    fD = (totalmove / distD) * (double)wj;
                }
                ax += (AccumT)(dxD * fD);
                ay += (AccumT)(dyD * fD);
                if (!IS_2D) {
                    az += (AccumT)(dzD * fD);
                }
            }
        }
    }

    mx[i] = (float)ax;
    my[i] = (float)ay;
    if (!IS_2D) {
        mz[i] = (float)az;
    }
}

/**
 * Kernel 3: Normalize forces by N, clamp displacement vector magnitude to maxmove,
 * integrate positions with momentum dampening and currcool, and optionally shift lastMove.
 */
template <bool IS_2D, bool USE_MOMENTUM, bool SHIFT_LAST_MOVE>
__global__ void clampAndUpdateKernel(
    int n,
    double invN,
    double maxmove,
    double multdamp,
    double currcool,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    float* __restrict__ px,
    float* __restrict__ py,
    float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz,
    float* __restrict__ lmx,
    float* __restrict__ lmy,
    float* __restrict__ lmz) {

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n) {
        return;
    }
    if (moveOnlySelected && selectedMask[i] == 0) {
        mx[i] = 0.0f;
        my[i] = 0.0f;
        mz[i] = 0.0f;
        return;
    }

    double vx = (double)mx[i] * invN;
    double vy = (double)my[i] * invN;
    double vz = IS_2D ? 0.0 : ((double)mz[i] * invN);

    const double totaldist = IS_2D ? sqrt(vx * vx + vy * vy) : sqrt(vx * vx + vy * vy + vz * vz);
    if (totaldist > maxmove) {
        const double scale = maxmove / totaldist;
        vx *= scale;
        vy *= scale;
        if (!IS_2D) {
            vz *= scale;
        }
    }

    const float fvx = (float)vx;
    const float fvy = (float)vy;
    const float fvz = IS_2D ? 0.0f : (float)vz;

    mx[i] = fvx;
    my[i] = fvy;
    mz[i] = fvz;

    const float multdampF = (float)multdamp;
    const float sx = USE_MOMENTUM ? (lmx[i] * multdampF + fvx) : (fvx * multdampF + fvx);
    const float sy = USE_MOMENTUM ? (lmy[i] * multdampF + fvy) : (fvy * multdampF + fvy);
    px[i] = (float)((double)px[i] + currcool * (double)sx);
    py[i] = (float)((double)py[i] + currcool * (double)sy);

    if (!IS_2D) {
        const float sz = USE_MOMENTUM ? (lmz[i] * multdampF + fvz) : (fvz * multdampF + fvz);
        pz[i] = (float)((double)pz[i] + currcool * (double)sz);
    }

    if (SHIFT_LAST_MOVE) {
        lmx[i] = fvx;
        lmy[i] = fvy;
        lmz[i] = fvz;
    }
}

template <bool IS_2D, int REP_MODE, bool HAS_WEIGHTS>
static void launchRepulsionTyped(
    ClansCudaContext* ctx, int gridSize, int n, int repvalpow, float repfactor, bool moveOnlySelected) {
    repulsionKernel<IS_2D, REP_MODE, HAS_WEIGHTS><<<gridSize, TILE_SIZE, 0, ctx->stream>>>(
        n, repvalpow, repfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
        ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
}

static void launchRepulsion(
    ClansCudaContext* ctx, int n, bool is2d, bool hasWeights, int repvalpow, float repfactor, bool moveOnlySelected) {
    const int gridSize = (n + TILE_SIZE - 1) / TILE_SIZE;
    const int repMode = (repvalpow >= 1 && repvalpow <= 3) ? repvalpow : 0;
    if (is2d) {
        if (hasWeights) {
            if (repMode == 1) launchRepulsionTyped<true, 1, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 2) launchRepulsionTyped<true, 2, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 3) launchRepulsionTyped<true, 3, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else launchRepulsionTyped<true, 0, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
        } else {
            if (repMode == 1) launchRepulsionTyped<true, 1, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 2) launchRepulsionTyped<true, 2, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 3) launchRepulsionTyped<true, 3, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else launchRepulsionTyped<true, 0, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
        }
    } else {
        if (hasWeights) {
            if (repMode == 1) launchRepulsionTyped<false, 1, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 2) launchRepulsionTyped<false, 2, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 3) launchRepulsionTyped<false, 3, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else launchRepulsionTyped<false, 0, true>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
        } else {
            if (repMode == 1) launchRepulsionTyped<false, 1, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 2) launchRepulsionTyped<false, 2, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else if (repMode == 3) launchRepulsionTyped<false, 3, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
            else launchRepulsionTyped<false, 0, false>(ctx, gridSize, n, repvalpow, repfactor, moveOnlySelected);
        }
    }
}

template <bool IS_2D, int ATT_MODE, bool HAS_WEIGHTS>
static void launchAttractionTyped(
    ClansCudaContext* ctx, int gridSize, int n, float minattract, int attvalpow, float attfactor, bool moveOnlySelected) {
    attractionKernel<IS_2D, ATT_MODE, HAS_WEIGHTS><<<gridSize, BLOCK_1D, 0, ctx->stream>>>(
        n, minattract, attvalpow, attfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
        ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
        ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
}

static void launchAttraction(
    ClansCudaContext* ctx, int n, bool is2d, bool hasWeights, float minattract,
    int attvalpow, float attfactor, bool moveOnlySelected) {
    const int gridSize = (n + BLOCK_1D - 1) / BLOCK_1D;
    const int attMode = (attvalpow >= 1 && attvalpow <= 3) ? attvalpow : 0;
    if (is2d) {
        if (hasWeights) {
            if (attMode == 1) launchAttractionTyped<true, 1, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 2) launchAttractionTyped<true, 2, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 3) launchAttractionTyped<true, 3, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else launchAttractionTyped<true, 0, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
        } else {
            if (attMode == 1) launchAttractionTyped<true, 1, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 2) launchAttractionTyped<true, 2, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 3) launchAttractionTyped<true, 3, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else launchAttractionTyped<true, 0, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
        }
    } else {
        if (hasWeights) {
            if (attMode == 1) launchAttractionTyped<false, 1, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 2) launchAttractionTyped<false, 2, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 3) launchAttractionTyped<false, 3, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else launchAttractionTyped<false, 0, true>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
        } else {
            if (attMode == 1) launchAttractionTyped<false, 1, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 2) launchAttractionTyped<false, 2, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else if (attMode == 3) launchAttractionTyped<false, 3, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
            else launchAttractionTyped<false, 0, false>(ctx, gridSize, n, minattract, attvalpow, attfactor, moveOnlySelected);
        }
    }
}

template <bool IS_2D, bool USE_MOMENTUM>
static void launchClampTyped(
    ClansCudaContext* ctx, int gridSize, int n, double invN, double maxmove, double multdamp,
    double currcool, bool moveOnlySelected, bool shiftLastMove) {
    if (shiftLastMove) {
        clampAndUpdateKernel<IS_2D, USE_MOMENTUM, true><<<gridSize, BLOCK_1D, 0, ctx->stream>>>(
            n, invN, maxmove, multdamp, currcool, moveOnlySelected, ctx->d_selected,
            ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz,
            ctx->d_lmx, ctx->d_lmy, ctx->d_lmz);
    } else {
        clampAndUpdateKernel<IS_2D, USE_MOMENTUM, false><<<gridSize, BLOCK_1D, 0, ctx->stream>>>(
            n, invN, maxmove, multdamp, currcool, moveOnlySelected, ctx->d_selected,
            ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz,
            ctx->d_lmx, ctx->d_lmy, ctx->d_lmz);
    }
}

static void launchClampAndUpdate(
    ClansCudaContext* ctx, int n, bool is2d, bool useMomentum, double invN, double maxmove,
    double multdamp, double currcool, bool moveOnlySelected, bool shiftLastMove) {
    const int gridSize = (n + BLOCK_1D - 1) / BLOCK_1D;
    if (is2d) {
        if (useMomentum) {
            launchClampTyped<true, true>(ctx, gridSize, n, invN, maxmove, multdamp, currcool, moveOnlySelected, shiftLastMove);
        } else {
            launchClampTyped<true, false>(ctx, gridSize, n, invN, maxmove, multdamp, currcool, moveOnlySelected, shiftLastMove);
        }
    } else {
        if (useMomentum) {
            launchClampTyped<false, true>(ctx, gridSize, n, invN, maxmove, multdamp, currcool, moveOnlySelected, shiftLastMove);
        } else {
            launchClampTyped<false, false>(ctx, gridSize, n, invN, maxmove, multdamp, currcool, moveOnlySelected, shiftLastMove);
        }
    }
}

__device__ __forceinline__ int umapSamplePeerDevice(int roundNum, int i, int s, int n) {
    uint32_t h = ((uint32_t)roundNum * 0x9E3779B9u) ^ ((uint32_t)i * 0x85EBCA6Bu) ^ ((uint32_t)s * 0xC2B2AE35u);
    h ^= (h >> 16);
    h *= 0x85EBCA6Bu;
    h ^= (h >> 13);
    h *= 0xC2B2AE35u;
    h ^= (h >> 16);
    int j = (int)(h & 0x7FFFFFFFu) % (n - 1);
    if (j >= i) {
        j++;
    }
    return j;
}

template <bool IS_2D, bool HAS_WEIGHTS>
__global__ void repulsionFa2Kernel(
    int n,
    float repfactor,
    float invAvgMass,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const int* __restrict__ adjHead,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    __shared__ float sx[TILE_SIZE];
    __shared__ float sy[TILE_SIZE];
    __shared__ float sz[TILE_SIZE];
    __shared__ float smw[TILE_SIZE];

    const int i = blockIdx.x * TILE_SIZE + threadIdx.x;
    const bool valid = (i < n);
    const bool active = valid && (!moveOnlySelected || selectedMask[i] != 0);

    const float xi = valid ? px[i] : 0.0f;
    const float yi = valid ? py[i] : 0.0f;
    const float zi = (!IS_2D && valid) ? pz[i] : 0.0f;
    const float massI = valid ? ((float)(adjHead[i + 1] - adjHead[i] + 1) * invAvgMass) : 1.0f;
    const float rfI = repfactor * massI;

    float ax = 0.0f;
    float ay = 0.0f;
    float az = 0.0f;

    for (int tileStart = 0; tileStart < n; tileStart += TILE_SIZE) {
        const int jLoad = tileStart + threadIdx.x;
        if (jLoad < n) {
            sx[threadIdx.x] = px[jLoad];
            sy[threadIdx.x] = py[jLoad];
            if (!IS_2D) {
                sz[threadIdx.x] = pz[jLoad];
            }
            const float mj = (float)(adjHead[jLoad + 1] - adjHead[jLoad] + 1) * invAvgMass;
            const float wj = HAS_WEIGHTS ? weights[jLoad] : 1.0f;
            smw[threadIdx.x] = mj * wj;
        }
        __syncthreads();

        if (active) {
            const int tileEnd = (n - tileStart < TILE_SIZE) ? (n - tileStart) : TILE_SIZE;
            for (int t = 0; t < tileEnd; ++t) {
                const int j = tileStart + t;
                if (j == i) {
                    continue;
                }
                const float dx = sx[t] - xi;
                const float dy = sy[t] - yi;
                const float dz = IS_2D ? 0.0f : (sz[t] - zi);
                const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
                const float mwj = smw[t];
                if (d2 == 0.0f) {
                    const uint32_t h = ((uint32_t)i * 73856093u) ^ ((uint32_t)j * 19349663u) ^ 0x9e3779b9u;
                    const float scale = 0.001f * rfI * mwj;
                    ax += ((float)(h & 1023u) * (1.0f / 1024.0f) - 0.5f) * scale;
                    ay += ((float)((h >> 10) & 1023u) * (1.0f / 1024.0f) - 0.5f) * scale;
                    if (!IS_2D) {
                        az += ((float)((h >> 20) & 1023u) * (1.0f / 1024.0f) - 0.5f) * scale;
                    }
                } else {
                    const float inv = (rfI * mwj) / d2;
                    ax -= dx * inv;
                    ay -= dy * inv;
                    if (!IS_2D) {
                        az -= dz * inv;
                    }
                }
            }
        }
        __syncthreads();
    }

    if (valid) {
        if (active) {
            mx[i] = ax;
            my[i] = ay;
            mz[i] = IS_2D ? 0.0f : az;
        } else {
            mx[i] = 0.0f;
            my[i] = 0.0f;
            mz[i] = 0.0f;
        }
    }
}

template <bool IS_2D, bool HAS_WEIGHTS>
__global__ void attractionFa2Kernel(
    int n,
    float minattract,
    float attfactor,
    float invAvgMass,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const int* __restrict__ adjHead,
    const int* __restrict__ adjPeer,
    const float* __restrict__ adjAtt,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n || (moveOnlySelected && selectedMask[i] == 0)) {
        return;
    }

    const int eStart = adjHead[i];
    const int eEnd = adjHead[i + 1];
    const float massI = (float)(eEnd - eStart + 1) * invAvgMass;
    const float xi = px[i];
    const float yi = py[i];
    const float zi = IS_2D ? 0.0f : pz[i];
    const float wi = HAS_WEIGHTS ? weights[i] : 1.0f;

    float ax = mx[i] - xi * minattract * massI * wi;
    float ay = my[i] - yi * minattract * massI * wi;
    float az = IS_2D ? 0.0f : (mz[i] - zi * minattract * massI * wi);

    for (int e = eStart; e < eEnd; ++e) {
        const int p = adjPeer[e];
        const float a = adjAtt[e];
        const float wj = HAS_WEIGHTS ? weights[p] : 1.0f;
        const float dx = px[p] - xi;
        const float dy = py[p] - yi;
        const float dz = IS_2D ? 0.0f : (pz[p] - zi);
        const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
        if (a >= 0.0f) {
            float f;
            if (d2 > 1e-12f) {
                const float dist = sqrtf(d2);
                f = a * attfactor * (log1pf(dist) / dist) * wj;
            } else {
                f = a * attfactor * wj;
            }
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) {
                az += dz * f;
            }
        } else if (d2 > 0.0f) {
            const float f = (-wj) / (d2 * a * attfactor);
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) {
                az += dz * f;
            }
        }
    }

    mx[i] = ax;
    my[i] = ay;
    if (!IS_2D) {
        mz[i] = az;
    }
}

template <bool IS_2D, bool HAS_WEIGHTS>
__global__ void repulsionUmapKernel(
    int n,
    int roundNum,
    float umapRepScale,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n) {
        return;
    }
    if (moveOnlySelected && selectedMask[i] == 0) {
        mx[i] = 0.0f;
        my[i] = 0.0f;
        mz[i] = 0.0f;
        return;
    }

    const float xi = px[i];
    const float yi = py[i];
    const float zi = IS_2D ? 0.0f : pz[i];
    float ax = 0.0f;
    float ay = 0.0f;
    float az = 0.0f;

    if (n <= UMAP_NEG_SAMPLES + 1) {
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            const float dx = px[j] - xi;
            const float dy = py[j] - yi;
            const float dz = IS_2D ? 0.0f : (pz[j] - zi);
            const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
            const float wj = HAS_WEIGHTS ? weights[j] : 1.0f;
            const float inv = (2.0f * umapRepScale * wj) / ((UMAP_EPS + d2) * (1.0f + UMAP_A * d2));
            ax -= dx * inv;
            ay -= dy * inv;
            if (!IS_2D) az -= dz * inv;
        }
    } else {
        for (int s = 0; s < UMAP_NEG_SAMPLES; ++s) {
            const int j = umapSamplePeerDevice(roundNum, i, s, n);
            const float dx = px[j] - xi;
            const float dy = py[j] - yi;
            const float dz = IS_2D ? 0.0f : (pz[j] - zi);
            const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
            const float wj = HAS_WEIGHTS ? weights[j] : 1.0f;
            const float inv = (2.0f * umapRepScale * wj) / ((UMAP_EPS + d2) * (1.0f + UMAP_A * d2));
            ax -= dx * inv;
            ay -= dy * inv;
            if (!IS_2D) az -= dz * inv;
        }
    }

    mx[i] = ax;
    my[i] = ay;
    mz[i] = IS_2D ? 0.0f : az;
}

template <bool IS_2D, bool HAS_WEIGHTS>
__global__ void attractionUmapKernel(
    int n,
    float minattract,
    float attfactor,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const int* __restrict__ adjHead,
    const int* __restrict__ adjPeer,
    const float* __restrict__ adjAtt,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n || (moveOnlySelected && selectedMask[i] == 0)) {
        return;
    }

    const float xi = px[i];
    const float yi = py[i];
    const float zi = IS_2D ? 0.0f : pz[i];
    const float wi = HAS_WEIGHTS ? weights[i] : 1.0f;

    float ax = mx[i] - xi * minattract * wi;
    float ay = my[i] - yi * minattract * wi;
    float az = IS_2D ? 0.0f : (mz[i] - zi * minattract * wi);

    const int eStart = adjHead[i];
    const int eEnd = adjHead[i + 1];
    for (int e = eStart; e < eEnd; ++e) {
        const int p = adjPeer[e];
        const float a = adjAtt[e];
        const float wj = HAS_WEIGHTS ? weights[p] : 1.0f;
        const float dx = px[p] - xi;
        const float dy = py[p] - yi;
        const float dz = IS_2D ? 0.0f : (pz[p] - zi);
        const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
        if (a >= 0.0f) {
            const float f = (2.0f * UMAP_A * a * attfactor * wj) / (1.0f + UMAP_A * d2);
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) az += dz * f;
        } else if (d2 > 0.0f) {
            const float f = (-wj) / (d2 * a * attfactor);
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) az += dz * f;
        }
    }

    mx[i] = ax;
    my[i] = ay;
    if (!IS_2D) {
        mz[i] = az;
    }
}

template <bool IS_2D, bool HAS_WEIGHTS>
__global__ void repulsionTsneKernel(
    int n,
    float repfactor,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    __shared__ float sx[TILE_SIZE];
    __shared__ float sy[TILE_SIZE];
    __shared__ float sz[TILE_SIZE];
    __shared__ float sw[TILE_SIZE];

    const int i = blockIdx.x * TILE_SIZE + threadIdx.x;
    const bool valid = (i < n);
    const bool active = valid && (!moveOnlySelected || selectedMask[i] != 0);

    const float xi = valid ? px[i] : 0.0f;
    const float yi = valid ? py[i] : 0.0f;
    const float zi = (!IS_2D && valid) ? pz[i] : 0.0f;

    float rx = 0.0f;
    float ry = 0.0f;
    float rz = 0.0f;
    float sumQ = 0.0f;

    for (int tileStart = 0; tileStart < n; tileStart += TILE_SIZE) {
        const int jLoad = tileStart + threadIdx.x;
        if (jLoad < n) {
            sx[threadIdx.x] = px[jLoad];
            sy[threadIdx.x] = py[jLoad];
            if (!IS_2D) {
                sz[threadIdx.x] = pz[jLoad];
            }
            if (HAS_WEIGHTS) {
                sw[threadIdx.x] = weights[jLoad];
            }
        }
        __syncthreads();

        if (active) {
            const int tileEnd = (n - tileStart < TILE_SIZE) ? (n - tileStart) : TILE_SIZE;
            for (int t = 0; t < tileEnd; ++t) {
                const int j = tileStart + t;
                if (j == i) {
                    continue;
                }
                const float dx = sx[t] - xi;
                const float dy = sy[t] - yi;
                const float dz = IS_2D ? 0.0f : (sz[t] - zi);
                const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
                const float wj = HAS_WEIGHTS ? sw[t] : 1.0f;
                const float q = 1.0f / (1.0f + d2);
                const float q2 = q * q * wj;
                sumQ += q * wj;
                rx -= dx * q2;
                ry -= dy * q2;
                if (!IS_2D) rz -= dz * q2;
            }
        }
        __syncthreads();
    }

    if (valid) {
        if (active) {
            const float normScale = (sumQ > 1e-12f) ? (repfactor * (float)(n - 1) / sumQ) : 0.0f;
            mx[i] = rx * normScale;
            my[i] = ry * normScale;
            mz[i] = IS_2D ? 0.0f : (rz * normScale);
        } else {
            mx[i] = 0.0f;
            my[i] = 0.0f;
            mz[i] = 0.0f;
        }
    }
}

template <bool IS_2D, bool HAS_WEIGHTS, bool USE_ANCHORS>
__global__ void attractionTsneKernel(
    int n,
    float minattract,
    float attfactor,
    float anchorWeight,
    int anchorsPerNode,
    bool moveOnlySelected,
    const unsigned char* __restrict__ selectedMask,
    const float* __restrict__ weights,
    const int* __restrict__ adjHead,
    const int* __restrict__ adjPeer,
    const float* __restrict__ adjAtt,
    const int* __restrict__ anchorIdx,
    const float* __restrict__ anchorDist,
    const float* __restrict__ px,
    const float* __restrict__ py,
    const float* __restrict__ pz,
    float* __restrict__ mx,
    float* __restrict__ my,
    float* __restrict__ mz) {

    const int i = blockIdx.x * BLOCK_1D + threadIdx.x;
    if (i >= n || (moveOnlySelected && selectedMask[i] == 0)) {
        return;
    }

    const float xi = px[i];
    const float yi = py[i];
    const float zi = IS_2D ? 0.0f : pz[i];
    const float wi = HAS_WEIGHTS ? weights[i] : 1.0f;

    float ax = mx[i] - xi * minattract * wi;
    float ay = my[i] - yi * minattract * wi;
    float az = IS_2D ? 0.0f : (mz[i] - zi * minattract * wi);

    const int eStart = adjHead[i];
    const int eEnd = adjHead[i + 1];
    for (int e = eStart; e < eEnd; ++e) {
        const int p = adjPeer[e];
        const float a = adjAtt[e];
        const float wj = HAS_WEIGHTS ? weights[p] : 1.0f;
        const float dx = px[p] - xi;
        const float dy = py[p] - yi;
        const float dz = IS_2D ? 0.0f : (pz[p] - zi);
        const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
        if (a >= 0.0f) {
            const float f = (a * attfactor * wj) / (1.0f + d2);
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) az += dz * f;
        } else if (d2 > 0.0f) {
            const float f = (-wj) / (d2 * a * attfactor);
            ax += dx * f;
            ay += dy * f;
            if (!IS_2D) az += dz * f;
        }
    }

    if (USE_ANCHORS && anchorIdx != nullptr && anchorDist != nullptr && anchorsPerNode > 0) {
        const int base = i * anchorsPerNode;
        for (int k = 0; k < anchorsPerNode; ++k) {
            const int lm = anchorIdx[base + k];
            if (lm < 0) {
                break;
            }
            const float dx = px[lm] - xi;
            const float dy = py[lm] - yi;
            const float dz = IS_2D ? 0.0f : (pz[lm] - zi);
            const float d2 = IS_2D ? (dx * dx + dy * dy) : (dx * dx + dy * dy + dz * dz);
            if (d2 > 1e-8f) {
                const float dist = sqrtf(d2);
                const float targetD = anchorDist[base + k];
                const float f = anchorWeight * (dist - targetD) / (dist * (1.0f + targetD));
                ax += dx * f;
                ay += dy * f;
                if (!IS_2D) az += dz * f;
            }
        }
    }

    mx[i] = ax;
    my[i] = ay;
    if (!IS_2D) {
        mz[i] = az;
    }
}

static void launchFa2(
    ClansCudaContext* ctx, int n, int dirEdges, bool is2d, bool hasWeights,
    float minattract, float repfactor, float attfactor, bool moveOnlySelected) {
    const int gridRep = (n + TILE_SIZE - 1) / TILE_SIZE;
    const int gridAtt = (n + BLOCK_1D - 1) / BLOCK_1D;
    const float avgDeg = (n > 0) ? ((float)dirEdges / (float)n) : 1.0f;
    const float invAvgMass = 1.0f / (avgDeg + 1.0f);
    if (is2d) {
        if (hasWeights) {
            repulsionFa2Kernel<true, true><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights, ctx->d_adjHead,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionFa2Kernel<true, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        } else {
            repulsionFa2Kernel<true, false><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights, ctx->d_adjHead,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionFa2Kernel<true, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        }
    } else {
        if (hasWeights) {
            repulsionFa2Kernel<false, true><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights, ctx->d_adjHead,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionFa2Kernel<false, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        } else {
            repulsionFa2Kernel<false, false><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights, ctx->d_adjHead,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionFa2Kernel<false, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, invAvgMass, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        }
    }
}

static void launchUmap(
    ClansCudaContext* ctx, int n, int roundNum, bool is2d, bool hasWeights,
    float minattract, float repfactor, float attfactor, bool moveOnlySelected) {
    const int grid = (n + BLOCK_1D - 1) / BLOCK_1D;
    const float umapRepScale = (n <= 1)
            ? 0.0f
            : ((n <= UMAP_NEG_SAMPLES + 1)
                    ? repfactor
                    : (repfactor * ((float)(n - 1) / (float)UMAP_NEG_SAMPLES)));
    if (is2d) {
        if (hasWeights) {
            repulsionUmapKernel<true, true><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, roundNum, umapRepScale, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionUmapKernel<true, true><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        } else {
            repulsionUmapKernel<true, false><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, roundNum, umapRepScale, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionUmapKernel<true, false><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        }
    } else {
        if (hasWeights) {
            repulsionUmapKernel<false, true><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, roundNum, umapRepScale, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionUmapKernel<false, true><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        } else {
            repulsionUmapKernel<false, false><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, roundNum, umapRepScale, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            attractionUmapKernel<false, false><<<grid, BLOCK_1D, 0, ctx->stream>>>(
                n, minattract, attfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
        }
    }
}

static void launchTsneOrAnchorMap(
    ClansCudaContext* ctx, int n, int dirEdges, int roundNum, bool is2d, bool hasWeights,
    bool useAnchors, int anchorsPerNode, float minattract, float repfactor, float attfactor,
    bool moveOnlySelected) {
    const int gridRep = (n + TILE_SIZE - 1) / TILE_SIZE;
    const int gridAtt = (n + BLOCK_1D - 1) / BLOCK_1D;
    const float avgDeg = fmaxf(1.0f, (float)dirEdges / (float)(n > 0 ? n : 1));
    const float ramp = fminf(1.0f, fmaxf(0.05f, (float)roundNum / 20.0f));
    const float anchorWeight = (anchorsPerNode > 0)
            ? ((attfactor * avgDeg * 0.35f * ramp) / (float)anchorsPerNode)
            : 0.0f;
    const bool activeAnchors = useAnchors && (anchorsPerNode > 0)
            && (ctx->d_anchorIdx != nullptr) && (ctx->d_anchorDist != nullptr);

    if (is2d) {
        if (hasWeights) {
            repulsionTsneKernel<true, true><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            if (activeAnchors) {
                attractionTsneKernel<true, true, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, anchorWeight, anchorsPerNode, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    ctx->d_anchorIdx, ctx->d_anchorDist,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            } else {
                attractionTsneKernel<true, true, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, 0.0f, 0, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    nullptr, nullptr,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            }
        } else {
            repulsionTsneKernel<true, false><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            if (activeAnchors) {
                attractionTsneKernel<true, false, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, anchorWeight, anchorsPerNode, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    ctx->d_anchorIdx, ctx->d_anchorDist,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            } else {
                attractionTsneKernel<true, false, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, 0.0f, 0, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    nullptr, nullptr,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            }
        }
    } else {
        if (hasWeights) {
            repulsionTsneKernel<false, true><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            if (activeAnchors) {
                attractionTsneKernel<false, true, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, anchorWeight, anchorsPerNode, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    ctx->d_anchorIdx, ctx->d_anchorDist,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            } else {
                attractionTsneKernel<false, true, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, 0.0f, 0, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    nullptr, nullptr,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            }
        } else {
            repulsionTsneKernel<false, false><<<gridRep, TILE_SIZE, 0, ctx->stream>>>(
                n, repfactor, moveOnlySelected, ctx->d_selected, ctx->d_weights,
                ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            if (activeAnchors) {
                attractionTsneKernel<false, false, true><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, anchorWeight, anchorsPerNode, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    ctx->d_anchorIdx, ctx->d_anchorDist,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            } else {
                attractionTsneKernel<false, false, false><<<gridAtt, BLOCK_1D, 0, ctx->stream>>>(
                    n, minattract, attfactor, 0.0f, 0, moveOnlySelected,
                    ctx->d_selected, ctx->d_weights, ctx->d_adjHead, ctx->d_adjPeer, ctx->d_adjAtt,
                    nullptr, nullptr,
                    ctx->d_px, ctx->d_py, ctx->d_pz, ctx->d_mx, ctx->d_my, ctx->d_mz);
            }
        }
    }
}

extern "C" {

CLANS_JNI_EXPORT jstring JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeGetDeviceName(JNIEnv* env, jclass) {
    int count = 0;
    cudaError_t err = cudaGetDeviceCount(&count);
    if (err != cudaSuccess || count <= 0) {
        return nullptr;
    }
    int dev = 0;
    cudaGetDevice(&dev);
    cudaDeviceProp prop;
    if (cudaGetDeviceProperties(&prop, dev) != cudaSuccess) {
        return nullptr;
    }
    return env->NewStringUTF(prop.name);
}

CLANS_JNI_EXPORT jlong JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeCreate(JNIEnv* env, jclass) {
    int count = 0;
    if (!checkCuda(env, cudaGetDeviceCount(&count), "cudaGetDeviceCount")) {
        return 0;
    }
    if (count <= 0) {
        throwJavaException(env, "java/lang/IllegalStateException", "No CUDA-capable GPU device detected");
        return 0;
    }
    ClansCudaContext* ctx = (ClansCudaContext*)calloc(1, sizeof(ClansCudaContext));
    if (ctx == nullptr) {
        throwJavaException(env, "java/lang/OutOfMemoryError", "Unable to allocate ClansCudaContext");
        return 0;
    }
    if (!checkCuda(env, cudaStreamCreate(&ctx->stream), "cudaStreamCreate")) {
        free(ctx);
        return 0;
    }
    g_activeCudaContexts.fetch_add(1, std::memory_order_relaxed);
    return (jlong)(intptr_t)ctx;
}

CLANS_JNI_EXPORT void JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeDestroy(JNIEnv*, jclass, jlong handle) {
    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr) {
        return;
    }
    freeNodeBuffers(ctx);
    freeCsrBuffers(ctx);
    freeAnchorBuffers(ctx);
    if (ctx->stream != nullptr) {
        cudaStreamDestroy(ctx->stream);
        ctx->stream = nullptr;
    }
    free(ctx);
    if (g_activeCudaContexts.fetch_sub(1, std::memory_order_acq_rel) == 1) {
        cudaDeviceReset();
    }
}

CLANS_JNI_EXPORT void JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeUploadGraph(
    JNIEnv* env, jclass, jlong handle, jint n, jint dirEdges,
    jintArray adjHeadArr, jintArray adjPeerArr, jfloatArray adjAttArr, jfloatArray weightsArr) {

    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr || n <= 0) {
        return;
    }

    if (n > ctx->nodeCap) {
        freeNodeBuffers(ctx);
        const size_t fBytes = (size_t)n * sizeof(float);
        if (!checkCuda(env, cudaMalloc(&ctx->d_px, fBytes), "cudaMalloc d_px")) return;
        if (!checkCuda(env, cudaMalloc(&ctx->d_py, fBytes), "cudaMalloc d_py")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_pz, fBytes), "cudaMalloc d_pz")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_mx, fBytes), "cudaMalloc d_mx")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_my, fBytes), "cudaMalloc d_my")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_mz, fBytes), "cudaMalloc d_mz")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_lmx, fBytes), "cudaMalloc d_lmx")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_lmy, fBytes), "cudaMalloc d_lmy")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_lmz, fBytes), "cudaMalloc d_lmz")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_weights, fBytes), "cudaMalloc d_weights")) { freeNodeBuffers(ctx); return; }
        if (!checkCuda(env, cudaMalloc(&ctx->d_selected, (size_t)n), "cudaMalloc d_selected")) { freeNodeBuffers(ctx); return; }
        ctx->nodeCap = n;
    }

    const int headLen = n + 1;
    if (headLen > ctx->csrHeadCap) {
        if (ctx->d_adjHead) {
            cudaFree(ctx->d_adjHead);
            ctx->d_adjHead = nullptr;
        }
        if (!checkCuda(env, cudaMalloc(&ctx->d_adjHead, (size_t)headLen * sizeof(int)), "cudaMalloc d_adjHead")) return;
        ctx->csrHeadCap = headLen;
    }

    if (dirEdges > ctx->csrEdgeCap) {
        if (ctx->d_adjPeer) { cudaFree(ctx->d_adjPeer); ctx->d_adjPeer = nullptr; }
        if (ctx->d_adjAtt) { cudaFree(ctx->d_adjAtt); ctx->d_adjAtt = nullptr; }
        const int allocEdges = dirEdges > 0 ? dirEdges : 1;
        if (!checkCuda(env, cudaMalloc(&ctx->d_adjPeer, (size_t)allocEdges * sizeof(int)), "cudaMalloc d_adjPeer")) return;
        if (!checkCuda(env, cudaMalloc(&ctx->d_adjAtt, (size_t)allocEdges * sizeof(float)), "cudaMalloc d_adjAtt")) {
            cudaFree(ctx->d_adjPeer);
            ctx->d_adjPeer = nullptr;
            return;
        }
        ctx->csrEdgeCap = allocEdges;
    }

    jint* hHead = (jint*)env->GetPrimitiveArrayCritical(adjHeadArr, nullptr);
    if (hHead == nullptr) {
        throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical adjHead failed");
        return;
    }
    cudaError_t cErr = cudaMemcpyAsync(ctx->d_adjHead, hHead, (size_t)headLen * sizeof(int), cudaMemcpyHostToDevice, ctx->stream);
    cudaStreamSynchronize(ctx->stream);
    env->ReleasePrimitiveArrayCritical(adjHeadArr, hHead, JNI_ABORT);
    if (!checkCuda(env, cErr, "upload d_adjHead")) return;

    if (dirEdges > 0) {
        jint* hPeer = (jint*)env->GetPrimitiveArrayCritical(adjPeerArr, nullptr);
        if (hPeer == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical adjPeer failed");
            return;
        }
        cErr = cudaMemcpyAsync(ctx->d_adjPeer, hPeer, (size_t)dirEdges * sizeof(int), cudaMemcpyHostToDevice, ctx->stream);
        cudaStreamSynchronize(ctx->stream);
        env->ReleasePrimitiveArrayCritical(adjPeerArr, hPeer, JNI_ABORT);
        if (!checkCuda(env, cErr, "upload d_adjPeer")) return;

        jfloat* hAtt = (jfloat*)env->GetPrimitiveArrayCritical(adjAttArr, nullptr);
        if (hAtt == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical adjAtt failed");
            return;
        }
        cErr = cudaMemcpyAsync(ctx->d_adjAtt, hAtt, (size_t)dirEdges * sizeof(float), cudaMemcpyHostToDevice, ctx->stream);
        cudaStreamSynchronize(ctx->stream);
        env->ReleasePrimitiveArrayCritical(adjAttArr, hAtt, JNI_ABORT);
        if (!checkCuda(env, cErr, "upload d_adjAtt")) return;
    }

    if (weightsArr != nullptr) {
        jfloat* hWeights = (jfloat*)env->GetPrimitiveArrayCritical(weightsArr, nullptr);
        if (hWeights == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical weights failed");
            return;
        }
        cErr = cudaMemcpyAsync(ctx->d_weights, hWeights, (size_t)n * sizeof(float), cudaMemcpyHostToDevice, ctx->stream);
        cudaStreamSynchronize(ctx->stream);
        env->ReleasePrimitiveArrayCritical(weightsArr, hWeights, JNI_ABORT);
        if (!checkCuda(env, cErr, "upload d_weights")) return;
    }
}

CLANS_JNI_EXPORT void JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeUploadState(
    JNIEnv* env, jclass, jlong handle, jint n,
    jfloatArray pxArr, jfloatArray pyArr, jfloatArray pzArr,
    jfloatArray lmxArr, jfloatArray lmyArr, jfloatArray lmzArr,
    jboolean useMomentum, jboolean moveOnlySelected, jbyteArray selectedArr) {

    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr || n <= 0) {
        return;
    }
    const size_t fBytes = (size_t)n * sizeof(float);

    auto uploadFloat = [&](float* dPtr, jfloatArray jArr, const char* name) -> bool {
        jfloat* hPtr = (jfloat*)env->GetPrimitiveArrayCritical(jArr, nullptr);
        if (hPtr == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", name);
            return false;
        }
        cudaError_t err = cudaMemcpyAsync(dPtr, hPtr, fBytes, cudaMemcpyHostToDevice, ctx->stream);
        cudaStreamSynchronize(ctx->stream);
        env->ReleasePrimitiveArrayCritical(jArr, hPtr, JNI_ABORT);
        return checkCuda(env, err, name);
    };

    if (!uploadFloat(ctx->d_px, pxArr, "upload d_px")) return;
    if (!uploadFloat(ctx->d_py, pyArr, "upload d_py")) return;
    if (!uploadFloat(ctx->d_pz, pzArr, "upload d_pz")) return;

    if (useMomentum) {
        if (!uploadFloat(ctx->d_lmx, lmxArr, "upload d_lmx")) return;
        if (!uploadFloat(ctx->d_lmy, lmyArr, "upload d_lmy")) return;
        if (!uploadFloat(ctx->d_lmz, lmzArr, "upload d_lmz")) return;
    }

    if (moveOnlySelected && selectedArr != nullptr) {
        jbyte* hSel = (jbyte*)env->GetPrimitiveArrayCritical(selectedArr, nullptr);
        if (hSel == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", "upload d_selected");
            return;
        }
        cudaError_t err = cudaMemcpyAsync(ctx->d_selected, hSel, (size_t)n, cudaMemcpyHostToDevice, ctx->stream);
        cudaStreamSynchronize(ctx->stream);
        env->ReleasePrimitiveArrayCritical(selectedArr, hSel, JNI_ABORT);
        if (!checkCuda(env, err, "upload d_selected")) return;
    }
}

CLANS_JNI_EXPORT void JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeUploadAnchors(
    JNIEnv* env, jclass, jlong handle, jint n, jint anchorsPerNode,
    jintArray anchorIdxArr, jfloatArray anchorDistArr) {

    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr || n <= 0 || anchorsPerNode <= 0 || anchorIdxArr == nullptr || anchorDistArr == nullptr) {
        return;
    }
    const int totalSlots = n * anchorsPerNode;
    if (totalSlots > ctx->anchorCap) {
        freeAnchorBuffers(ctx);
        if (!checkCuda(env, cudaMalloc(&ctx->d_anchorIdx, (size_t)totalSlots * sizeof(int)), "cudaMalloc d_anchorIdx")) return;
        if (!checkCuda(env, cudaMalloc(&ctx->d_anchorDist, (size_t)totalSlots * sizeof(float)), "cudaMalloc d_anchorDist")) {
            cudaFree(ctx->d_anchorIdx);
            ctx->d_anchorIdx = nullptr;
            return;
        }
        ctx->anchorCap = totalSlots;
    }

    jint* hIdx = (jint*)env->GetPrimitiveArrayCritical(anchorIdxArr, nullptr);
    if (hIdx == nullptr) {
        throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical anchorIdx failed");
        return;
    }
    cudaError_t err = cudaMemcpyAsync(ctx->d_anchorIdx, hIdx, (size_t)totalSlots * sizeof(int), cudaMemcpyHostToDevice, ctx->stream);
    cudaStreamSynchronize(ctx->stream);
    env->ReleasePrimitiveArrayCritical(anchorIdxArr, hIdx, JNI_ABORT);
    if (!checkCuda(env, err, "upload d_anchorIdx")) return;

    jfloat* hDist = (jfloat*)env->GetPrimitiveArrayCritical(anchorDistArr, nullptr);
    if (hDist == nullptr) {
        throwJavaException(env, "java/lang/OutOfMemoryError", "GetPrimitiveArrayCritical anchorDist failed");
        return;
    }
    err = cudaMemcpyAsync(ctx->d_anchorDist, hDist, (size_t)totalSlots * sizeof(float), cudaMemcpyHostToDevice, ctx->stream);
    cudaStreamSynchronize(ctx->stream);
    env->ReleasePrimitiveArrayCritical(anchorDistArr, hDist, JNI_ABORT);
    checkCuda(env, err, "upload d_anchorDist");
}

CLANS_JNI_EXPORT jdouble JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeRunBatch(
    JNIEnv* env, jclass, jlong handle, jint n, jint rounds,
    jboolean is2d, jboolean useMomentum, jboolean hasWeights, jboolean moveOnlySelected,
    jint layoutEngine, jint firstRoundNumber, jint dirEdges, jint anchorsPerNode,
    jdouble currcool, jdouble cooling,
    jfloat minattract, jint repvalpow, jfloat repfactor,
    jint attvalpow, jfloat attfactor, jfloat maxmove, jfloat dampening) {

    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr || n <= 0 || rounds <= 0) {
        return currcool;
    }

    const double invN = 1.0 / (double)n;
    const double multdamp = (double)(1.0f - dampening);
    double cool = (double)currcool;
    const double coolStep = (double)cooling;
    const bool is2dB = (is2d != 0);
    const bool hasWB = (hasWeights != 0);
    const bool selOnlyB = (moveOnlySelected != 0);

    for (int r = 0; r < rounds; ++r) {
        const int roundNum = firstRoundNumber + r;
        if (layoutEngine == ENGINE_FA2) {
            launchFa2(ctx, n, dirEdges, is2dB, hasWB, minattract, repfactor, attfactor, selOnlyB);
        } else if (layoutEngine == ENGINE_UMAP) {
            launchUmap(ctx, n, roundNum, is2dB, hasWB, minattract, repfactor, attfactor, selOnlyB);
        } else if (layoutEngine == ENGINE_TSNE) {
            launchTsneOrAnchorMap(ctx, n, dirEdges, roundNum, is2dB, hasWB, false, 0,
                                  minattract, repfactor, attfactor, selOnlyB);
        } else if (layoutEngine == ENGINE_ANCHORMAP) {
            launchTsneOrAnchorMap(ctx, n, dirEdges, roundNum, is2dB, hasWB, true, anchorsPerNode,
                                  minattract, repfactor, attfactor, selOnlyB);
        } else {
            launchRepulsion(ctx, n, is2dB, hasWB, repvalpow, repfactor, selOnlyB);
            launchAttraction(ctx, n, is2dB, hasWB, minattract, attvalpow, attfactor, selOnlyB);
        }
        cool *= coolStep;
        const bool shiftLastMove = (useMomentum != 0) && (r + 1 < rounds);
        launchClampAndUpdate(ctx, n, is2dB, useMomentum != 0, invN, (double)maxmove, multdamp,
                             cool, selOnlyB, shiftLastMove);
    }

    cudaError_t launchErr = cudaGetLastError();
    if (!checkCuda(env, launchErr, "kernel launch")) {
        return currcool;
    }
    if (!checkCuda(env, cudaStreamSynchronize(ctx->stream), "cudaStreamSynchronize")) {
        return currcool;
    }
    return (jdouble)cool;
}

CLANS_JNI_EXPORT void JNICALL
Java_clans_algorithms_fruchtermanreingold_CudaFruchtermanReingold_nativeDownloadState(
    JNIEnv* env, jclass, jlong handle, jint n,
    jfloatArray pxArr, jfloatArray pyArr, jfloatArray pzArr,
    jfloatArray mxArr, jfloatArray myArr, jfloatArray mzArr,
    jfloatArray lmxArr, jfloatArray lmyArr, jfloatArray lmzArr,
    jboolean useMomentum) {

    ClansCudaContext* ctx = (ClansCudaContext*)(intptr_t)handle;
    if (ctx == nullptr || n <= 0) {
        return;
    }
    const size_t fBytes = (size_t)n * sizeof(float);

    auto downloadFloat = [&](float* dPtr, jfloatArray jArr, const char* name) -> bool {
        jfloat* hPtr = (jfloat*)env->GetPrimitiveArrayCritical(jArr, nullptr);
        if (hPtr == nullptr) {
            throwJavaException(env, "java/lang/OutOfMemoryError", name);
            return false;
        }
        cudaError_t err = cudaMemcpyAsync(hPtr, dPtr, fBytes, cudaMemcpyDeviceToHost, ctx->stream);
        if (err == cudaSuccess) {
            err = cudaStreamSynchronize(ctx->stream);
        }
        env->ReleasePrimitiveArrayCritical(jArr, hPtr, 0);
        return checkCuda(env, err, name);
    };

    if (!downloadFloat(ctx->d_px, pxArr, "download d_px")) return;
    if (!downloadFloat(ctx->d_py, pyArr, "download d_py")) return;
    if (!downloadFloat(ctx->d_pz, pzArr, "download d_pz")) return;
    if (!downloadFloat(ctx->d_mx, mxArr, "download d_mx")) return;
    if (!downloadFloat(ctx->d_my, myArr, "download d_my")) return;
    if (!downloadFloat(ctx->d_mz, mzArr, "download d_mz")) return;

    if (useMomentum) {
        if (!downloadFloat(ctx->d_lmx, lmxArr, "download d_lmx")) return;
        if (!downloadFloat(ctx->d_lmy, lmyArr, "download d_lmy")) return;
        if (!downloadFloat(ctx->d_lmz, lmzArr, "download d_lmz")) return;
    }
}

} // extern "C"
