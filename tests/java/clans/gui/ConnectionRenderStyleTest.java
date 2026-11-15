package clans.gui;

import static org.junit.jupiter.api.Assertions.*;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;

import org.junit.jupiter.api.Test;

import clans.model.proteins.MinimalAttractionValue;

public class ConnectionRenderStyleTest {

    @Test
    void thresholdRelativeBinningReactsToPValueThresholdWithoutMutatingAtt() {
        float maxNegLn = (float) -Math.log(1e-180);
        float attWeak = (float) (-Math.log(1e-4) / maxNegLn);
        float attMid = (float) (-Math.log(1e-50) / maxNegLn);
        float attStrong = (float) (-Math.log(1e-120) / maxNegLn);
        float attExact = 1.0f;

        MinimalAttractionValue[] edges = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, attWeak),
                new MinimalAttractionValue(1, 2, attMid),
                new MinimalAttractionValue(2, 3, attStrong),
                new MinimalAttractionValue(3, 4, attExact)
        };

        int[][] binsAt1e4 = ConnectionRenderStyle.binConnections(
                edges, 10, true, false, 1e-4, false, maxNegLn, 0f, null);

        // Physics att values must remain completely untouched
        assertEquals(attWeak, edges[0].att, 1e-6f);
        assertEquals(attMid, edges[1].att, 1e-6f);
        assertEquals(attStrong, edges[2].att, 1e-6f);
        assertEquals(attExact, edges[3].att, 1e-6f);

        assertEquals(4, ConnectionRenderStyle.countVisibleEdges(binsAt1e4));
        // Weakest edge at threshold 1e-4 goes to bin 0; exact match goes to bin 9
        assertTrue(containsEdge(binsAt1e4[0], 0, 1));
        assertTrue(containsEdge(binsAt1e4[9], 3, 4));
        // Mid (1e-50) and strong (1e-120) are separated into distinct higher bins
        int midBinAt1e4 = findEdgeBucket(binsAt1e4, 1, 2);
        int strongBinAt1e4 = findEdgeBucket(binsAt1e4, 2, 3);
        assertTrue(midBinAt1e4 > 0);
        assertTrue(strongBinAt1e4 > midBinAt1e4);

        // Tightening threshold to 1e-50 shifts the 1e-50 edge down to bin 0
        MinimalAttractionValue[] filteredEdges = new MinimalAttractionValue[] {
                new MinimalAttractionValue(1, 2, attMid),
                new MinimalAttractionValue(2, 3, attStrong),
                new MinimalAttractionValue(3, 4, attExact)
        };
        int[][] binsAt1e50 = ConnectionRenderStyle.binConnections(
                filteredEdges, 10, true, false, 1e-50, false, maxNegLn, 0f, null);
        assertTrue(containsEdge(binsAt1e50[0], 1, 2));
        assertTrue(containsEdge(binsAt1e50[9], 3, 4));
    }

    @Test
    void powerCompressionBoostsMidRangeAndPreservesMonotonicity() {
        float maxNegLn = (float) -Math.log(1e-180);
        float att = (float) (-Math.log(1e-30) / maxNegLn);

        float linear = ConnectionRenderStyle.computeVisualScore(
                att, false, false, maxNegLn, 0f, (float) -Math.log(1e-4), maxNegLn);
        float compressed = ConnectionRenderStyle.computeVisualScore(
                att, true, false, maxNegLn, 0f, (float) -Math.log(1e-4), maxNegLn);

        assertTrue(compressed > linear, "Power compression should boost mid-range E-value visibility");
        assertTrue(compressed > 0f && compressed < 1f);
    }

    @Test
    void scValAndCustomCutoffModesBinCorrectly() {
        MinimalAttractionValue[] edges = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, 0.0f),
                new MinimalAttractionValue(1, 2, 0.2f),
                new MinimalAttractionValue(2, 3, 0.8f),
                new MinimalAttractionValue(3, 4, 1.0f)
        };

        int[][] scBins = ConnectionRenderStyle.binConnections(
                edges, 10, true, false, 0.0, true, 1.0f, 0.0f, null);
        assertEquals(3, ConnectionRenderStyle.countVisibleEdges(scBins));
        assertTrue(containsEdge(scBins[0], 1, 2));
        assertTrue(containsEdge(scBins[9], 3, 4));

        float[] customCutoffs = new float[] { 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f };
        int[][] customBins = ConnectionRenderStyle.binConnections(
                edges, 10, false, false, 1e-4, false, 1.0f, 0.0f, customCutoffs);
        assertEquals(3, ConnectionRenderStyle.countVisibleEdges(customBins));
        assertTrue(containsEdge(customBins[1], 1, 2));
        assertTrue(containsEdge(customBins[7], 2, 3));
        assertTrue(containsEdge(customBins[9], 3, 4));
    }

    @Test
    void displayPaletteAppliesAlphaGradientAndForceOpaqueOverride() {
        Color[] base = ConnectionRenderStyle.createDefaultPalette(10);
        assertEquals(new Color(0, 0, 0), base[9], "Best bin should reach pure black");

        Color[] alphaPalette = ConnectionRenderStyle.buildDisplayPalette(
                base, ConnectionRenderStyle.OpacityPreset.BALANCED, false);
        assertEquals(10, alphaPalette.length);
        assertEquals(ConnectionRenderStyle.OpacityPreset.BALANCED.getMinAlpha(), alphaPalette[0].getAlpha());
        assertEquals(ConnectionRenderStyle.OpacityPreset.BALANCED.getMaxAlpha(), alphaPalette[9].getAlpha());
        assertEquals(base[0].getRed(), alphaPalette[0].getRed());
        assertEquals(0, alphaPalette[9].getRed());

        Color[] opaquePalette = ConnectionRenderStyle.buildDisplayPalette(
                base, ConnectionRenderStyle.OpacityPreset.BALANCED, true);
        for (Color c : opaquePalette) {
            assertEquals(255, c.getAlpha());
        }
    }

    @Test
    void fastAlphaRasterizerBlendsOverlappingLinesAndClipsSafely() {
        int[] pixels = new int[100 * 100];
        int bgRgb = Color.WHITE.getRGB();
        int[][] drawOrder = new int[][] { new int[] { 0, 1, 2, 3, 4, 5 } };
        Color[] palette = new Color[] { new Color(0, 0, 0, 64) };
        int[][] drawArr = new int[][] {
                { 10, 50 }, { 90, 50 },       // horizontal line across (50, 50)
                { 50, 10 }, { 50, 90 },       // vertical line crossing at (50, 50)
                { -50, -50 }, { 150, 150 }    // diagonal clipped line also crossing (50, 50)
        };

        ConnectionRenderStyle.drawAlphaLinesToBuffer(
                pixels, 100, 100, bgRgb, 0, 0, drawOrder, palette, drawArr);

        int singleLinePixel = pixels[50 * 100 + 20] & 0xFF;
        int tripleOverlapPixel = pixels[50 * 100 + 50] & 0xFF;
        int untouchedBgPixel = pixels[20 * 100 + 5] & 0xFF;

        assertEquals(255, untouchedBgPixel);
        assertTrue(singleLinePixel < 255 && singleLinePixel > 150);
        assertTrue(tripleOverlapPixel < singleLinePixel,
                "Overlapping translucent lines should accumulate darker intensity");
    }

    @Test
    void benchmarkOpaqueVsFastAlphaLineRendering() {
        final int edgeCount = 120_000;
        final int width = 1000;
        final int height = 800;
        int[][] drawArr = new int[edgeCount * 2][2];
        int[] bucket = new int[edgeCount * 2];
        for (int i = 0; i < edgeCount; i++) {
            int u = i * 2;
            int v = u + 1;
            drawArr[u][0] = (i * 37) % width;
            drawArr[u][1] = (i * 53) % height;
            drawArr[v][0] = (i * 71 + 100) % width;
            drawArr[v][1] = (i * 97 + 100) % height;
            bucket[u] = u;
            bucket[v] = v;
        }
        int[][] drawOrder = new int[][] { bucket };

        BufferedImage img = new BufferedImage(width, height, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        int[] pixels = ((java.awt.image.DataBufferInt) img.getRaster().getDataBuffer()).getData();
        Color[] opaque = new Color[] { new Color(40, 40, 40, 255) };
        Color[] alpha = new Color[] { new Color(0, 0, 0, 64) };

        // Warmup
        drawBatchG2d(g, opaque[0], drawArr, edgeCount);
        ConnectionRenderStyle.drawAlphaLinesToBuffer(
                pixels, width, height, Color.WHITE.getRGB(), 0, 0, drawOrder, alpha, drawArr);

        long t0 = System.nanoTime();
        drawBatchG2d(g, opaque[0], drawArr, edgeCount);
        long opaqueMs = (System.nanoTime() - t0) / 1_000_000L;

        long t1 = System.nanoTime();
        ConnectionRenderStyle.drawAlphaLinesToBuffer(
                pixels, width, height, Color.WHITE.getRGB(), 0, 0, drawOrder, alpha, drawArr);
        long fastAlphaMs = (System.nanoTime() - t1) / 1_000_000L;

        g.dispose();
        System.out.printf("Render microbenchmark (%d edges, 1000x800): opaqueG2D=%d ms, fastAlphaBuffer=%d ms%n",
                edgeCount, opaqueMs, fastAlphaMs);
        assertTrue(fastAlphaMs >= 0 && opaqueMs >= 0);
    }

    @Test
    void superfamilyAdaptiveModeMaximizesContrastForSkewedDatasetsAndFormatsLegend() {
        float maxNegLn = (float) -Math.log(1e-180);
        MinimalAttractionValue[] edges = new MinimalAttractionValue[1000];
        // 950 weak/moderate superfamily edges in 1e-5 .. 1e-10
        for (int i = 0; i < 950; i++) {
            double exp = -5.0 - 5.0 * ((double) i / 949.0);
            float att = (float) ((-exp * Math.log(10.0)) / maxNegLn);
            edges[i] = new MinimalAttractionValue(i, i + 1, att);
        }
        // 50 strong outlier edges in 1e-50 .. 1e-180
        for (int i = 950; i < 1000; i++) {
            double exp = -50.0 - 130.0 * ((double) (i - 950) / 49.0);
            float att = (float) ((-exp * Math.log(10.0)) / maxNegLn);
            edges[i] = new MinimalAttractionValue(i, i + 1, att);
        }

        int[][] linearBins = ConnectionRenderStyle.binConnections(
                edges, 10, ConnectionRenderStyle.ScalingMode.LINEAR,
                1e-4, false, maxNegLn, 0f, null);
        int[][] adaptiveBins = ConnectionRenderStyle.binConnections(
                edges, 10, ConnectionRenderStyle.ScalingMode.SUPERFAMILY_ADAPTIVE,
                1e-4, false, maxNegLn, 0f, null);

        // In linear mode, all 950 weak/moderate edges collapse into bin 0
        assertEquals(950, linearBins[0].length / 2);

        // In Superfamily Adaptive mode, those 950 edges spread across at least 5 distinct bins
        int nonEmptyLowerBins = 0;
        for (int b = 0; b < 9; b++) {
            if (adaptiveBins[b].length > 0) {
                nonEmptyLowerBins++;
            }
        }
        assertTrue(nonEmptyLowerBins >= 5,
                "Adaptive mode should spread superfamily edges across multiple bins, got " + nonEmptyLowerBins);
        assertTrue(adaptiveBins[9].length > 0, "Strongest edges should still populate top bin 9");

        ConnectionRenderStyle.LegendInfo legend = ConnectionRenderStyle.computeLegendInfo(
                edges, 10, ConnectionRenderStyle.ScalingMode.SUPERFAMILY_ADAPTIVE,
                1e-4, false, maxNegLn, 0f, null);
        assertTrue(legend.title.contains("Adaptive / Superfamily"));
        assertNotNull(legend.boundaryLabels[0]);
        assertFalse(legend.boundaryLabels[0].isEmpty());
        assertTrue(legend.boundaryLabels[0].startsWith("1e-"), "Expected E-value label, got " + legend.boundaryLabels[0]);

        // Even with 4.9e-324 extreme scale, weakest BALANCED line on white should be clearly visible (<= 225)
        Color[] balanced = ConnectionRenderStyle.buildDisplayPalette(
                ConnectionRenderStyle.createDefaultPalette(10),
                ConnectionRenderStyle.OpacityPreset.BALANCED,
                false);
        double a0 = balanced[0].getAlpha() / 255.0;
        double effectiveGray0 = balanced[0].getRed() * a0 + 255.0 * (1.0 - a0);
        assertTrue(effectiveGray0 <= 225.0, "Weakest BALANCED line must be visible on white, got gray=" + effectiveGray0);
    }

    private static void drawBatchG2d(Graphics2D g, Color color, int[][] drawArr, int edgeCount) {
        g.setColor(Color.WHITE);
        g.fillRect(0, 0, 1000, 800);
        g.setColor(color);
        for (int i = 0; i < edgeCount; i++) {
            int u = i * 2;
            int v = u + 1;
            g.drawLine(drawArr[u][0], drawArr[u][1], drawArr[v][0], drawArr[v][1]);
        }
    }

    private static boolean containsEdge(int[] bucket, int u, int v) {
        for (int i = 0; i < bucket.length; i += 2) {
            if (bucket[i] == u && bucket[i + 1] == v) {
                return true;
            }
        }
        return false;
    }

    private static int findEdgeBucket(int[][] bins, int u, int v) {
        for (int b = 0; b < bins.length; b++) {
            if (containsEdge(bins[b], u, v)) {
                return b;
            }
        }
        return -1;
    }
}
