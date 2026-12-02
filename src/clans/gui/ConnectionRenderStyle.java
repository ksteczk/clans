package clans.gui;

import java.awt.Color;
import java.util.Locale;

import clans.model.proteins.MinimalAttractionValue;

/**
 * Encapsulates visual scaling, alpha-blended palette generation, adaptive superfamily
 * quantile equalization, legend formatting, and LOD thresholds for connection rendering
 * without mutating physics attraction values.
 */
public final class ConnectionRenderStyle {

    public enum ScalingMode {
        SUPERFAMILY_ADAPTIVE("Adaptive / Superfamily (Quantile)"),
        POWER_CONTRAST("Power contrast (-log10)"),
        LINEAR("Linear (-log10)"),
        CUSTOM("Custom cutoffs");

        private final String label;

        ScalingMode(String label) {
            this.label = label;
        }

        public String getLabel() {
            return label;
        }
    }

    public enum OpacityPreset {
        OPAQUE("100% (Opaque)", 255, 255),
        HIGH("85% (Strong)", 130, 250),
        BALANCED("65% (Balanced)", 80, 240),
        LIGHT("40% (Light)", 45, 205),
        ULTRA_LIGHT("20% (Dense Graphs)", 22, 145);

        private final String label;
        private final int minAlpha;
        private final int maxAlpha;

        OpacityPreset(String label, int minAlpha, int maxAlpha) {
            this.label = label;
            this.minAlpha = minAlpha;
            this.maxAlpha = maxAlpha;
        }

        public String getLabel() {
            return label;
        }

        public int getMinAlpha() {
            return minAlpha;
        }

        public int getMaxAlpha() {
            return maxAlpha;
        }
    }

    public static final class LegendInfo {
        public final String title;
        public final String[] boundaryLabels;

        public LegendInfo(String title, String[] boundaryLabels) {
            this.title = title;
            this.boundaryLabels = boundaryLabels;
        }
    }

    public static final float DEFAULT_CONTRAST_GAMMA = 0.65f;
    public static final int LOD_OPAQUE_EDGE_THRESHOLD = 50_000;
    public static final int LOD_HIDE_EDGES_THRESHOLD = 250_000;
    public static final int LOD_RESTORE_DELAY_MS = 2000;
    private static final int QUANTILE_SAMPLE_LIMIT = 131_072;

    private ScalingMode scalingMode = ScalingMode.SUPERFAMILY_ADAPTIVE;
    private OpacityPreset opacityPreset = OpacityPreset.BALANCED;
    private boolean autoOptimizeOnRotate = true;

    public ScalingMode getScalingMode() {
        return scalingMode;
    }

    public void setScalingMode(ScalingMode scalingMode) {
        this.scalingMode = (scalingMode != null) ? scalingMode : ScalingMode.SUPERFAMILY_ADAPTIVE;
    }

    public boolean isAutoScaleToThreshold() {
        return scalingMode != ScalingMode.CUSTOM;
    }

    public void setAutoScaleToThreshold(boolean autoScaleToThreshold) {
        if (!autoScaleToThreshold) {
            this.scalingMode = ScalingMode.CUSTOM;
        } else if (this.scalingMode == ScalingMode.CUSTOM) {
            this.scalingMode = ScalingMode.SUPERFAMILY_ADAPTIVE;
        }
    }

    public boolean isPowerCompression() {
        return scalingMode == ScalingMode.POWER_CONTRAST;
    }

    public void setPowerCompression(boolean powerCompression) {
        this.scalingMode = powerCompression ? ScalingMode.POWER_CONTRAST : ScalingMode.LINEAR;
    }

    public OpacityPreset getOpacityPreset() {
        return opacityPreset;
    }

    public void setOpacityPreset(OpacityPreset opacityPreset) {
        this.opacityPreset = (opacityPreset != null) ? opacityPreset : OpacityPreset.BALANCED;
    }

    public boolean isAutoOptimizeOnRotate() {
        return autoOptimizeOnRotate;
    }

    public void setAutoOptimizeOnRotate(boolean autoOptimizeOnRotate) {
        this.autoOptimizeOnRotate = autoOptimizeOnRotate;
    }

    /**
     * Creates the default grayscale palette ending in pure black (0, 0, 0).
     */
    public static Color[] createDefaultPalette(int count) {
        Color[] result = new Color[count];
        int worst = 120;
        int best = 0;
        int denom = Math.max(1, count - 1);
        for (int i = 0; i < count; i++) {
            float t = (float) i / (float) denom;
            int gray = Math.round(worst + t * (best - worst));
            result[i] = new Color(gray, gray, gray);
        }
        return result;
    }

    /**
     * Builds display colors with bucket-graded alpha transparency.
     */
    public static Color[] buildDisplayPalette(Color[] baseColors, OpacityPreset preset, boolean forceOpaque) {
        if (baseColors == null) {
            return new Color[0];
        }
        int count = baseColors.length;
        Color[] display = new Color[count];
        OpacityPreset activePreset = (preset != null) ? preset : OpacityPreset.BALANCED;
        boolean opaque = forceOpaque || activePreset == OpacityPreset.OPAQUE;
        int denom = Math.max(1, count - 1);
        for (int i = 0; i < count; i++) {
            Color base = baseColors[i];
            if (base == null) {
                base = Color.BLACK;
            }
            if (opaque) {
                display[i] = (base.getAlpha() == 255)
                        ? base
                        : new Color(base.getRed(), base.getGreen(), base.getBlue(), 255);
            } else {
                float u = (count <= 1) ? 1.0f : (float) i / (float) denom;
                int alpha = Math.round(activePreset.minAlpha + u * (activePreset.maxAlpha - activePreset.minAlpha));
                alpha = Math.max(1, Math.min(255, alpha));
                display[i] = new Color(base.getRed(), base.getGreen(), base.getBlue(), alpha);
            }
        }
        return display;
    }

    /**
     * Counts total visible edges across packed draw-order buckets.
     */
    public static int countVisibleEdges(int[][] drawOrder) {
        if (drawOrder == null) {
            return 0;
        }
        int total = 0;
        for (int i = 0; i < drawOrder.length; i++) {
            if (drawOrder[i] != null) {
                total += drawOrder[i].length / 2;
            }
        }
        return total;
    }

    /**
     * Rasterizes alpha-blended connection buckets directly into a TYPE_INT_RGB pixel buffer
     * to avoid Java2D per-pixel MaskFill overhead on software/X11 surfaces.
     */
    public static void drawAlphaLinesToBuffer(
            int[] pixels,
            int width,
            int height,
            int bgRgb,
            int offsetX,
            int offsetY,
            int[][] drawOrder,
            Color[] palette,
            int[][] drawArr) {
        java.util.Arrays.fill(pixels, bgRgb & 0x00FFFFFF);
        if (drawOrder == null || palette == null || drawArr == null || width <= 0 || height <= 0) {
            return;
        }
        int maxX = width - 1;
        int maxY = height - 1;
        int limit = Math.min(drawOrder.length, palette.length);
        for (int b = 0; b < limit; b++) {
            int[] bucket = drawOrder[b];
            if (bucket == null || bucket.length < 2) {
                continue;
            }
            Color color = palette[b];
            int alpha = color.getAlpha();
            if (alpha <= 0) {
                continue;
            }
            int cr = color.getRed();
            int cg = color.getGreen();
            int cb = color.getBlue();
            int invAlpha = 255 - alpha;
            int srcR = cr * alpha;
            int srcG = cg * alpha;
            int srcB = cb * alpha;
            int opaqueRgb = (cr << 16) | (cg << 8) | cb;

            for (int j = bucket.length - 2; j >= 0; j -= 2) {
                int u = bucket[j];
                int v = bucket[j + 1];
                if (u < 0 || u >= drawArr.length || v < 0 || v >= drawArr.length) {
                    continue;
                }
                int x0 = drawArr[u][0] + offsetX;
                int y0 = drawArr[u][1] + offsetY;
                int x1 = drawArr[v][0] + offsetX;
                int y1 = drawArr[v][1] + offsetY;

                if ((x0 < 0 && x1 < 0) || (x0 > maxX && x1 > maxX)
                        || (y0 < 0 && y1 < 0) || (y0 > maxY && y1 > maxY)) {
                    continue;
                }
                drawClippedBresenham(
                        pixels, width, height, maxX, maxY,
                        x0, y0, x1, y1,
                        alpha, invAlpha, srcR, srcG, srcB, opaqueRgb);
            }
        }
    }

    private static void drawClippedBresenham(
            int[] pixels,
            int width,
            int height,
            int maxX,
            int maxY,
            int x0,
            int y0,
            int x1,
            int y1,
            int alpha,
            int invAlpha,
            int srcR,
            int srcG,
            int srcB,
            int opaqueRgb) {
        int code0 = outCode(x0, y0, maxX, maxY);
        int code1 = outCode(x1, y1, maxX, maxY);
        while (true) {
            if ((code0 | code1) == 0) {
                break;
            }
            if ((code0 & code1) != 0) {
                return;
            }
            int codeOut = (code0 != 0) ? code0 : code1;
            int x = 0;
            int y = 0;
            if ((codeOut & 8) != 0) {
                x = x0 + (int) ((long) (x1 - x0) * (maxY - y0) / (y1 - y0));
                y = maxY;
            } else if ((codeOut & 4) != 0) {
                x = x0 + (int) ((long) (x1 - x0) * (-y0) / (y1 - y0));
                y = 0;
            } else if ((codeOut & 2) != 0) {
                y = y0 + (int) ((long) (y1 - y0) * (maxX - x0) / (x1 - x0));
                x = maxX;
            } else {
                y = y0 + (int) ((long) (y1 - y0) * (-x0) / (x1 - x0));
                x = 0;
            }
            if (codeOut == code0) {
                x0 = x;
                y0 = y;
                code0 = outCode(x0, y0, maxX, maxY);
            } else {
                x1 = x;
                y1 = y;
                code1 = outCode(x1, y1, maxX, maxY);
            }
        }

        int dx = Math.abs(x1 - x0);
        int dy = Math.abs(y1 - y0);
        int sx = (x0 < x1) ? 1 : -1;
        int sy = (y0 < y1) ? 1 : -1;
        int err = dx - dy;

        if (alpha >= 255) {
            while (true) {
                pixels[y0 * width + x0] = opaqueRgb;
                if (x0 == x1 && y0 == y1) {
                    break;
                }
                int e2 = err << 1;
                if (e2 > -dy) {
                    err -= dy;
                    x0 += sx;
                }
                if (e2 < dx) {
                    err += dx;
                    y0 += sy;
                }
            }
        } else {
            while (true) {
                int idx = y0 * width + x0;
                int dst = pixels[idx];
                int dr = (dst >> 16) & 0xFF;
                int dg = (dst >> 8) & 0xFF;
                int db = dst & 0xFF;
                int r = (srcR + dr * invAlpha + 127) / 255;
                int g = (srcG + dg * invAlpha + 127) / 255;
                int b = (srcB + db * invAlpha + 127) / 255;
                pixels[idx] = (r << 16) | (g << 8) | b;
                if (x0 == x1 && y0 == y1) {
                    break;
                }
                int e2 = err << 1;
                if (e2 > -dy) {
                    err -= dy;
                    x0 += sx;
                }
                if (e2 < dx) {
                    err += dx;
                    y0 += sy;
                }
            }
        }
    }

    private static int outCode(int x, int y, int maxX, int maxY) {
        int code = 0;
        if (x < 0) {
            code |= 1;
        } else if (x > maxX) {
            code |= 2;
        }
        if (y < 0) {
            code |= 4;
        } else if (y > maxY) {
            code |= 8;
        }
        return code;
    }

    /**
     * Bins visible edges into color buckets without mutating attractionValues.
     */
    public static int[][] binConnections(
            MinimalAttractionValue[] attvals,
            int colornum,
            boolean autoScaleToThreshold,
            boolean powerCompression,
            double pvalueThreshold,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float[] customCutoffs) {
        ScalingMode mode = !autoScaleToThreshold
                ? ScalingMode.CUSTOM
                : (powerCompression ? ScalingMode.POWER_CONTRAST : ScalingMode.LINEAR);
        return binConnections(
                attvals, colornum, mode, pvalueThreshold, usescval, p2attfactor, p2attoffset, customCutoffs);
    }

    /**
     * Bins visible edges into color buckets using the specified {@link ScalingMode}.
     */
    public static int[][] binConnections(
            MinimalAttractionValue[] attvals,
            int colornum,
            ScalingMode mode,
            double pvalueThreshold,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float[] customCutoffs) {
        int[][] retarr = new int[colornum][];
        if (attvals == null || attvals.length == 0 || colornum <= 0) {
            for (int i = 0; i < colornum; i++) {
                retarr[i] = new int[0];
            }
            return retarr;
        }

        if (mode == ScalingMode.CUSTOM) {
            return binWithCustomCutoffs(attvals, colornum, customCutoffs);
        }

        float[] quantileCutoffs = (mode == ScalingMode.SUPERFAMILY_ADAPTIVE)
                ? buildQuantileCutoffs(attvals, colornum)
                : null;
        float[] bounds = (quantileCutoffs == null)
                ? computeScoreBounds(attvals, pvalueThreshold, usescval, p2attfactor, p2attoffset)
                : null;
        float sMin = (bounds != null) ? bounds[0] : 0f;
        float sMax = (bounds != null) ? bounds[1] : 1f;

        int[] counts = new int[colornum];
        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if (att <= 0f) {
                continue;
            }
            int bucket = bucketForScaledEdge(
                    att, colornum, mode, usescval, p2attfactor, p2attoffset, sMin, sMax, quantileCutoffs);
            counts[bucket]++;
        }

        int[] writePos = new int[colornum];
        for (int i = 0; i < colornum; i++) {
            retarr[i] = new int[counts[i] * 2];
        }

        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if (att <= 0f) {
                continue;
            }
            int bucket = bucketForScaledEdge(
                    att, colornum, mode, usescval, p2attfactor, p2attoffset, sMin, sMax, quantileCutoffs);
            int p = writePos[bucket];
            retarr[bucket][p] = attvals[i].query;
            retarr[bucket][p + 1] = attvals[i].hit;
            writePos[bucket] = p + 2;
        }

        return retarr;
    }

    /**
     * Computes human-readable legend title and boundary tick labels matching the active scaling mode.
     */
    public static LegendInfo computeLegendInfo(
            MinimalAttractionValue[] attvals,
            int colornum,
            ScalingMode mode,
            double pvalueThreshold,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float[] customCutoffs) {
        String title = (usescval ? "Edge score (" : "Edge E/P-value (") + mode.getLabel() + ")";
        String[] labels = new String[colornum + 1];
        if (attvals == null || attvals.length == 0 || colornum <= 0) {
            for (int i = 0; i <= colornum; i++) {
                labels[i] = "";
            }
            return new LegendInfo(title, labels);
        }

        if (mode == ScalingMode.CUSTOM && customCutoffs != null && customCutoffs.length >= colornum) {
            for (int i = 0; i < colornum; i++) {
                labels[i] = formatAttValue(customCutoffs[i], usescval, p2attfactor, p2attoffset);
            }
            labels[colornum] = formatAttValue(1.0f, usescval, p2attfactor, p2attoffset);
            return new LegendInfo(title, labels);
        }

        float[] quantileCutoffs = (mode == ScalingMode.SUPERFAMILY_ADAPTIVE)
                ? buildQuantileCutoffs(attvals, colornum)
                : null;
        float[] bounds = (quantileCutoffs == null)
                ? computeScoreBounds(attvals, pvalueThreshold, usescval, p2attfactor, p2attoffset)
                : null;
        float sMin = (bounds != null) ? bounds[0] : 0f;
        float sMax = (bounds != null) ? bounds[1] : 1f;

        float[] minAttInBin = new float[colornum];
        float[] maxAttInBin = new float[colornum];
        java.util.Arrays.fill(minAttInBin, Float.MAX_VALUE);
        java.util.Arrays.fill(maxAttInBin, -Float.MAX_VALUE);

        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if (att <= 0f) {
                continue;
            }
            int b = bucketForScaledEdge(
                    att, colornum, mode, usescval, p2attfactor, p2attoffset, sMin, sMax, quantileCutoffs);
            if (att < minAttInBin[b]) {
                minAttInBin[b] = att;
            }
            if (att > maxAttInBin[b]) {
                maxAttInBin[b] = att;
            }
        }

        float lastValid = 0f;
        for (int i = 0; i < colornum; i++) {
            if (minAttInBin[i] != Float.MAX_VALUE) {
                labels[i] = formatAttValue(minAttInBin[i], usescval, p2attfactor, p2attoffset);
                lastValid = maxAttInBin[i];
            } else {
                labels[i] = "";
            }
        }
        labels[colornum] = (lastValid > 0f)
                ? formatAttValue(lastValid, usescval, p2attfactor, p2attoffset)
                : "";
        return new LegendInfo(title, labels);
    }

    private static String formatAttValue(float att, boolean usescval, float p2attfactor, float p2attoffset) {
        if (!usescval && p2attfactor > 0f) {
            if (att >= 0.99999f) {
                return "0";
            }
            double negLn = att * p2attfactor + p2attoffset;
            double log10Val = -negLn / Math.log(10.0);
            if (log10Val > -0.01) {
                return "1";
            }
            long exp = (long) Math.floor(log10Val);
            double mantissa = Math.pow(10.0, log10Val - exp);
            if (mantissa >= 9.5) {
                mantissa = 1.0;
                exp++;
            }
            if (Math.abs(mantissa - 1.0) < 0.15) {
                return "1e" + exp;
            }
            return String.format(Locale.ROOT, "%.0fe%d", mantissa, exp);
        }
        return String.format(Locale.ROOT, "%.2g", att);
    }

    private static float[] computeScoreBounds(
            MinimalAttractionValue[] attvals,
            double pvalueThreshold,
            boolean usescval,
            float p2attfactor,
            float p2attoffset) {
        if (!usescval && p2attfactor > 0f) {
            float thresholdLog = (pvalueThreshold > 0.0 && pvalueThreshold < 1.0)
                    ? (float) -Math.log(pvalueThreshold)
                    : p2attoffset;
            float sMin = Math.max(p2attoffset, thresholdLog);
            float sMax = p2attoffset + p2attfactor;
            return new float[] { sMin, sMax };
        }
        float minPositive = Float.MAX_VALUE;
        float maxPositive = -Float.MAX_VALUE;
        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if (att > 0f) {
                if (att < minPositive) {
                    minPositive = att;
                }
                if (att > maxPositive) {
                    maxPositive = att;
                }
            }
        }
        if (minPositive == Float.MAX_VALUE) {
            return new float[] { 0f, 1f };
        }
        return new float[] { minPositive, maxPositive };
    }

    /**
     * Computes exact (or deterministically strided sample) empirical quantile cutoffs so
     * heavily skewed superfamily datasets allocate equal visual contrast across all buckets
     * regardless of extreme outliers.
     */
    private static float[] buildQuantileCutoffs(MinimalAttractionValue[] attvals, int colornum) {
        if (attvals == null || attvals.length == 0 || colornum <= 1) {
            return null;
        }
        int stride = Math.max(1, attvals.length / QUANTILE_SAMPLE_LIMIT);
        int cap = (attvals.length + stride - 1) / stride;
        float[] sample = new float[cap];
        int count = 0;
        for (int i = 0; i < attvals.length; i += stride) {
            float att = attvals[i].att;
            if (att > 0f) {
                sample[count++] = att;
            }
        }
        if (count == 0) {
            for (int i = 0; i < attvals.length; i++) {
                float att = attvals[i].att;
                if (att > 0f) {
                    sample[count++] = att;
                    if (count == cap) {
                        break;
                    }
                }
            }
        }
        if (count == 0) {
            return null;
        }
        java.util.Arrays.sort(sample, 0, count);
        float[] cutoffs = new float[colornum - 1];
        for (int b = 0; b < colornum - 1; b++) {
            int idx = (int) (((long) (b + 1) * (count - 1)) / colornum);
            cutoffs[b] = sample[idx];
        }
        return cutoffs;
    }

    static int bucketForScaledEdge(
            float att,
            int colornum,
            ScalingMode mode,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float sMin,
            float sMax,
            float[] quantileCutoffs) {
        if (mode == ScalingMode.SUPERFAMILY_ADAPTIVE && quantileCutoffs != null && quantileCutoffs.length == colornum - 1) {
            int lastCut = colornum - 2;
            if (att > quantileCutoffs[lastCut]) {
                return colornum - 1;
            }
            for (int b = 0; b <= lastCut; b++) {
                if (att <= quantileCutoffs[b]) {
                    if (att == quantileCutoffs[b]) {
                        int hi = b;
                        while (hi < lastCut && quantileCutoffs[hi + 1] == att) {
                            hi++;
                        }
                        if (hi == lastCut) {
                            return colornum - 1;
                        }
                        if (b == 0) {
                            return 0;
                        }
                        return (b + hi + 1) / 2;
                    }
                    return b;
                }
            }
            return colornum - 1;
        }
        float t = computeLinearNormalized(att, usescval, p2attfactor, p2attoffset, sMin, sMax);
        if (mode == ScalingMode.POWER_CONTRAST && t > 0f && t < 1f) {
            t = (float) Math.pow(t, DEFAULT_CONTRAST_GAMMA);
        }
        int bucket = (int) (t * colornum);
        if (bucket >= colornum) {
            bucket = colornum - 1;
        } else if (bucket < 0) {
            bucket = 0;
        }
        return bucket;
    }

    static float computeVisualScore(
            float att,
            boolean powerCompression,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float sMin,
            float sMax) {
        float t = computeLinearNormalized(att, usescval, p2attfactor, p2attoffset, sMin, sMax);
        if (powerCompression && t > 0f && t < 1f) {
            t = (float) Math.pow(t, DEFAULT_CONTRAST_GAMMA);
        }
        return t;
    }

    private static float computeLinearNormalized(
            float att,
            boolean usescval,
            float p2attfactor,
            float p2attoffset,
            float sMin,
            float sMax) {
        if (!usescval && p2attfactor > 0f) {
            if (att >= 1.0f) {
                return 1.0f;
            }
            float rawScore = att * p2attfactor + p2attoffset;
            float span = sMax - sMin;
            if (span <= 1e-6f) {
                return clamp01(att);
            }
            return clamp01((rawScore - sMin) / span);
        }
        float span = sMax - sMin;
        if (span <= 1e-6f) {
            return 1.0f;
        }
        return clamp01((att - sMin) / span);
    }

    private static float clamp01(float val) {
        if (val <= 0f) {
            return 0f;
        }
        if (val >= 1f) {
            return 1f;
        }
        return val;
    }

    private static int[][] binWithCustomCutoffs(
            MinimalAttractionValue[] attvals,
            int colornum,
            float[] colorcutoffs) {
        int[][] retarr = new int[colornum][];
        int[] counts = new int[colornum];
        int maxBins = Math.min(colornum, colorcutoffs.length);
        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if ((att == 0) || (att <= colorcutoffs[0])) {
                continue;
            }
            for (int j = 0; j < maxBins; j++) {
                if (j < maxBins - 1) {
                    if (att <= colorcutoffs[j + 1]) {
                        counts[j]++;
                        break;
                    }
                } else if (att > colorcutoffs[j]) {
                    counts[j]++;
                    break;
                }
            }
        }

        int[] writePos = new int[colornum];
        for (int i = 0; i < colornum; i++) {
            retarr[i] = new int[counts[i] * 2];
        }

        for (int i = attvals.length; --i >= 0;) {
            float att = attvals[i].att;
            if ((att == 0) || (att <= colorcutoffs[0])) {
                continue;
            }
            for (int j = 0; j < maxBins; j++) {
                if (j < maxBins - 1) {
                    if (att <= colorcutoffs[j + 1]) {
                        int p = writePos[j];
                        retarr[j][p] = attvals[i].query;
                        retarr[j][p + 1] = attvals[i].hit;
                        writePos[j] = p + 2;
                        break;
                    }
                } else if (att > colorcutoffs[j]) {
                    int p = writePos[j];
                    retarr[j][p] = attvals[i].query;
                    retarr[j][p + 1] = attvals[i].hit;
                    writePos[j] = p + 2;
                    break;
                }
            }
        }

        return retarr;
    }
}
