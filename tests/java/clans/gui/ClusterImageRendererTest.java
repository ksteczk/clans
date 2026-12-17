package clans.gui;

import static org.junit.jupiter.api.Assertions.*;

import java.awt.Color;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.HashMap;
import java.util.Vector;

import javax.imageio.ImageIO;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import clans.model.ClusterData;
import clans.model.SequenceGroup;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalAttractionValue;
import clans.model.proteins.MinimalHsp;

public class ClusterImageRendererTest {

    @TempDir
    File tempDir;

    @Test
    void pngAndPdfExportsRenderGroupsInOrderWithAlphaConnections() throws Exception {
        ClusterData data = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
                new HashMap<String, Integer>(), 10.0, 0.1, -1f, 0, 1, false, "", "blastp ", true,
                "makeblastdb -dbtype prot", new String[0], new StringBuffer(), "");
        data.elements = 4;
        data.drawarrtmp = new int[][] {
                { 200, 150 },
                { 400, 150 },
                { 400, 350 },
                { 200, 350 }
        };
        data.colorarr = ConnectionRenderStyle.createDefaultPalette(10);
        data.p2attfactor = 100f;
        data.p2attoffset = 0f;
        data.pvalue_threshold = 1e-4;
        data.attractionValues = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, 0.2f),
                new MinimalAttractionValue(1, 2, 0.8f),
                new MinimalAttractionValue(2, 3, 1.0f)
        };
        data.draworder = ConnectionRenderStyle.binConnections(
                data.attractionValues, 10, true, true, data.pvalue_threshold,
                false, data.p2attfactor, data.p2attoffset, data.colorcutoffs);

        // Group 0 (top, BLUE) and Group 1 (bottom, RED) both contain sequence 0 -> BLUE must paint on top of RED
        // Group 2 (GREEN) is hidden -> must not be drawn
        SequenceGroup g0 = new SequenceGroup("top", new int[] { 0, 1 }, 8, 0, Color.BLUE);
        int[][] tri = new int[][] {
                { 0, 6, -6 },
                { -6, 6, 6 },
                { 3 }
        };
        SequenceGroup g1 = new SequenceGroup("bottom", new int[] { 0, 2 }, 8, 1, Color.RED);
        g1.polygon = tri;
        SequenceGroup g2 = new SequenceGroup("hidden", new int[] { 3 }, 8, 0, Color.GREEN);
        g2.hide = true;
        data.seqgroupsvec = new Vector<>();
        data.seqgroupsvec.add(g0);
        data.seqgroupsvec.add(g1);
        data.seqgroupsvec.add(g2);

        File pngFile = new File(tempDir, "export_test.png");
        ClusterImageRenderer.exportToPng(
                pngFile, data, null, 800, 600, 14.0, 1.25, true, true, Color.WHITE, Color.DARK_GRAY);
        assertTrue(pngFile.exists() && pngFile.length() > 0);

        BufferedImage loaded = ImageIO.read(pngFile);
        assertNotNull(loaded);
        assertEquals(800, loaded.getWidth());
        assertEquals(600, loaded.getHeight());
        assertEquals(0, (loaded.getRGB(10, 10) >>> 24) & 0xFF,
                "PNG background should be transparent (alpha=0)");
        assertTrue(((loaded.getRGB(300, 150) >>> 24) & 0xFF) > 0,
                "Connection line on transparent PNG background must have non-zero alpha");

        // Sequence 0 is at (200, 150) which maps 1:1 in 800x600 fallback viewport -> must be BLUE (group 0 on top)
        Color center0 = new Color(loaded.getRGB(200, 150));
        assertTrue(center0.getBlue() > 200 && center0.getRed() < 60,
                "Top group (index 0) should render over lower groups, got " + center0);

        // Sequence 2 is only in group 1 (RED) -> must be RED
        Color center2 = new Color(loaded.getRGB(400, 350));
        assertTrue(center2.getRed() > 200 && center2.getBlue() < 60,
                "Visible group 1 polygon should render in RED, got " + center2);

        // Sequence 3 is only in hidden group 2 -> must render as WHITE ungrouped symbol
        Color center3 = new Color(loaded.getRGB(200, 350));
        assertTrue(center3.getRed() > 240 && center3.getGreen() > 240 && center3.getBlue() > 240,
                "Ungrouped sequence should render with WHITE fill, got " + center3);

        // Fast preview should also render ungrouped sequence as WHITE and top group as BLUE
        BufferedImage preview = ClusterImageRenderer.renderPreviewImage(
                data, null, 800, 600, 14.0, 1.25, true, true, Color.WHITE);
        Color prevCenter0 = new Color(preview.getRGB(200, 150));
        Color prevCenter3 = new Color(preview.getRGB(200, 350));
        assertTrue(prevCenter0.getBlue() > 200 && prevCenter0.getRed() < 60);
        assertTrue(prevCenter3.getRed() > 240 && prevCenter3.getGreen() > 240 && prevCenter3.getBlue() > 240);

        File pdfFile = new File(tempDir, "export_test.pdf");
        ClusterImageRenderer.exportToPdf(
                pdfFile, data, null, 1200, 900, 14.0, 1.0, true, true, false, Color.WHITE, Color.DARK_GRAY);
        assertTrue(pdfFile.exists() && pdfFile.length() > 100);
        String pdfText = new String(Files.readAllBytes(pdfFile.toPath()), StandardCharsets.ISO_8859_1);
        assertTrue(pdfText.startsWith("%PDF-1.4"));
        assertTrue(pdfText.contains("/MediaBox [0 0 1200.000 900.000]"));
        assertTrue(pdfText.contains("/ExtGState"));
        assertTrue(pdfText.contains("/Helvetica"));
        assertTrue(pdfText.contains("/Filter /FlateDecode"));
        assertTrue(pdfText.contains("%%EOF"));

        // Exporting with showLegend=true must expand total output height while keeping plot dimensions unchanged
        File pngLegendFile = new File(tempDir, "export_legend.png");
        int expectedLegendH = ClusterImageRenderer.computeLegendBandHeight(800, 600, true);
        assertTrue(expectedLegendH > 40);
        ClusterImageRenderer.exportToPng(
                pngLegendFile, data, null, 800, 600, 14.0, 1.25, true, true, true, Color.WHITE, Color.DARK_GRAY);
        BufferedImage loadedLegend = ImageIO.read(pngLegendFile);
        assertEquals(800, loadedLegend.getWidth());
        assertEquals(600 + expectedLegendH, loadedLegend.getHeight());
        Color legendPlotCenter0 = new Color(loadedLegend.getRGB(200, 150));
        assertTrue(legendPlotCenter0.getBlue() > 200 && legendPlotCenter0.getRed() < 60,
                "Plot coordinates must remain unshifted when footer legend expands height");

        File pdfLegendFile = new File(tempDir, "export_legend.pdf");
        int expectedPdfLegendH = ClusterImageRenderer.computeLegendBandHeight(1200, 900, true);
        ClusterImageRenderer.exportToPdf(
                pdfLegendFile, data, null, 1200, 900, 14.0, 1.0, true, true, true, Color.WHITE, Color.DARK_GRAY);
        String pdfLegendText = new String(Files.readAllBytes(pdfLegendFile.toPath()), StandardCharsets.ISO_8859_1);
        assertTrue(pdfLegendText.contains(String.format(java.util.Locale.ROOT, "/MediaBox [0 0 1200.000 %.3f]",
                (double) (900 + expectedPdfLegendH))));
    }

    @Test
    void blacknessBalanceAndAutoSymbolSizeBehaveMonotonically() {
        Color[] base = ConnectionRenderStyle.createDefaultPalette(10);
        Color[] defaultPal = ClusterImageRenderer.computeBalancedPalette(
                base, ConnectionRenderStyle.OpacityPreset.BALANCED, 1.0);
        Color[] darkerPal = ClusterImageRenderer.computeBalancedPalette(
                base, ConnectionRenderStyle.OpacityPreset.BALANCED, 1.8);
        Color[] lighterPal = ClusterImageRenderer.computeBalancedPalette(
                base, ConnectionRenderStyle.OpacityPreset.BALANCED, 0.4);

        assertTrue(darkerPal[0].getAlpha() > defaultPal[0].getAlpha());
        assertTrue(darkerPal[0].getRed() < defaultPal[0].getRed());
        assertTrue(lighterPal[5].getAlpha() < defaultPal[5].getAlpha());

        double smallSize = ClusterImageRenderer.computeAutoSymbolSize(50);
        double largeSize = ClusterImageRenderer.computeAutoSymbolSize(50_000);
        assertTrue(smallSize > largeSize);
        assertTrue(largeSize >= 4.0 && smallSize <= 12.0);
    }

    @Test
    void groupLegendExportsSeparatePngAndPdfWithRoundSymbolsAndArialFont() throws Exception {
        ClusterData data = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
                new HashMap<String, Integer>(), 10.0, 0.1, -1f, 0, 1, false, "", "blastp ", true,
                "makeblastdb -dbtype prot", new String[0], new StringBuffer(), "");
        data.elements = 4;

        SequenceGroup g0 = new SequenceGroup("Kinase_A", new int[] { 0, 1 }, 8, 0, Color.BLUE);
        SequenceGroup g1 = new SequenceGroup("Phosphatase_B", new int[] { 2 }, 8, 1, Color.RED);
        g1.polygon = new int[][] { { 0, 6, -6 }, { -6, 6, 6 }, { 3 } };
        SequenceGroup gHidden = new SequenceGroup("Hidden_C", new int[] { 3 }, 8, 0, Color.GREEN);
        gHidden.hide = true;
        SequenceGroup gEmpty = new SequenceGroup("Empty_D", new int[0], 8, 0, Color.MAGENTA);

        data.seqgroupsvec = new Vector<>();
        data.seqgroupsvec.add(g0);
        data.seqgroupsvec.add(g1);
        data.seqgroupsvec.add(gHidden);
        data.seqgroupsvec.add(gEmpty);

        java.util.List<SequenceGroup> visible = ClusterImageRenderer.collectVisibleGroups(data);
        assertEquals(2, visible.size());
        assertEquals("Kinase_A", visible.get(0).name);
        assertEquals("Phosphatase_B", visible.get(1).name);

        assertEquals("Arial", ClusterImageRenderer.createGroupLegendFont(18).getName());

        File mainPng = new File(tempDir, "figure1.png");
        File legendPng = ClusterImageRenderer.buildGroupLegendFile(mainPng);
        assertEquals("legend_figure1.png", legendPng.getName());
        assertEquals(mainPng.getParentFile(), legendPng.getParentFile());

        boolean pngWritten = ClusterImageRenderer.exportGroupLegendToPng(
                legendPng, data, null, 1920, 1440, 10.0, 1.5, Color.DARK_GRAY, Color.WHITE);
        assertTrue(pngWritten);
        assertTrue(legendPng.exists() && legendPng.length() > 0);

        BufferedImage img = ImageIO.read(legendPng);
        assertNotNull(img);
        assertEquals(0, (img.getRGB(0, 0) >>> 24) & 0xFF, "PNG group legend must have transparent background");

        boolean foundBlueCircle = false;
        boolean foundRedCircle = false;
        boolean foundGreenHidden = false;
        for (int y = 0; y < img.getHeight(); y++) {
            for (int x = 0; x < img.getWidth(); x++) {
                int argb = img.getRGB(x, y);
                if (((argb >>> 24) & 0xFF) < 200) {
                    continue;
                }
                int r = (argb >> 16) & 0xFF;
                int g = (argb >> 8) & 0xFF;
                int b = argb & 0xFF;
                if (b > 200 && r < 40 && g < 40) {
                    foundBlueCircle = true;
                } else if (r > 200 && g < 40 && b < 40) {
                    foundRedCircle = true;
                } else if (g > 200 && r < 40 && b < 40) {
                    foundGreenHidden = true;
                }
            }
        }
        assertTrue(foundBlueCircle, "Legend PNG must draw BLUE round symbol for Kinase_A");
        assertTrue(foundRedCircle, "Legend PNG must draw RED round symbol for Phosphatase_B");
        assertFalse(foundGreenHidden, "Hidden group must not appear in legend PNG");

        File legendPdf = ClusterImageRenderer.buildGroupLegendFile(new File(tempDir, "figure1.pdf"));
        assertEquals("legend_figure1.pdf", legendPdf.getName());
        boolean pdfWritten = ClusterImageRenderer.exportGroupLegendToPdf(
                legendPdf, data, null, 1920, 1440, 10.0, 1.5, Color.DARK_GRAY, Color.WHITE);
        assertTrue(pdfWritten);
        String pdfText = new String(Files.readAllBytes(legendPdf.toPath()), StandardCharsets.ISO_8859_1);
        assertTrue(pdfText.startsWith("%PDF-1.4"));
        assertTrue(pdfText.contains("/Filter /FlateDecode"));
        assertTrue(pdfText.contains("%%EOF"));

        // Verify visible group names are encoded in decompressed PDF content stream
        String uncompressed = extractPdfStreamText(Files.readAllBytes(legendPdf.toPath()));
        assertTrue(uncompressed.contains("(Kinase_A) Tj"));
        assertTrue(uncompressed.contains("(Phosphatase_B) Tj"));
        assertFalse(uncompressed.contains("Hidden_C"));

        // No visible groups -> no legend file emitted
        g0.hide = true;
        g1.hide = true;
        File emptyLegend = new File(tempDir, "legend_empty.png");
        assertFalse(ClusterImageRenderer.exportGroupLegendToPng(
                emptyLegend, data, null, 1920, 1440, 10.0, 1.5, Color.DARK_GRAY, Color.WHITE));
        assertFalse(emptyLegend.exists());
    }

    private static String extractPdfStreamText(byte[] pdfBytes) throws Exception {
        String iso = new String(pdfBytes, StandardCharsets.ISO_8859_1);
        int sIdx = iso.indexOf("stream\n") + "stream\n".length();
        int eIdx = iso.indexOf("\nendstream", sIdx);
        byte[] compressed = new byte[eIdx - sIdx];
        System.arraycopy(pdfBytes, sIdx, compressed, 0, compressed.length);
        try (java.util.zip.InflaterInputStream inf = new java.util.zip.InflaterInputStream(
                new java.io.ByteArrayInputStream(compressed))) {
            java.io.ByteArrayOutputStream out = new java.io.ByteArrayOutputStream();
            byte[] buf = new byte[1024];
            int n;
            while ((n = inf.read(buf)) >= 0) {
                out.write(buf, 0, n);
            }
            return out.toString(StandardCharsets.US_ASCII.name());
        }
    }
}
