package clans.gui;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.FontMetrics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import javax.imageio.ImageIO;

import clans.io.VectorPdfExporter;
import clans.model.ClusterData;
import clans.model.SequenceGroup;

/**
 * Shared high-quality antialiased renderer for preview, PNG export, and vector PDF export.
 * Preserves the exact aspect ratio of the active clustering viewport, connection opacity,
 * and visible group layering order.
 */
public final class ClusterImageRenderer {

    public static final Color DEFAULT_OUTLINE_COLOR = new Color(95, 95, 95);

    private ClusterImageRenderer() {
    }

    /**
     * Computes a sensible default symbol diameter (in viewport pixels) for the dataset size.
     */
    public static double computeAutoSymbolSize(int elementCount) {
        int safeCount = Math.max(16, elementCount);
        double size = 220.0 / Math.sqrt(safeCount);
        return Math.max(4.0, Math.min(12.0, Math.round(size * 2.0) / 2.0));
    }

    /**
     * Computes a sensible default outline thickness (in viewport pixels) for the given symbol size.
     */
    public static double computeAutoOutlineWidth(double baseSymbolSize) {
        double w = baseSymbolSize * 0.12;
        return Math.max(0.5, Math.min(2.2, Math.round(w * 4.0) / 4.0));
    }

    /**
     * Adjusts connection bucket colors and alpha according to the blackness balance multiplier [0.1 .. 2.0].
     */
    public static Color[] computeBalancedPalette(
            Color[] baseColors,
            ConnectionRenderStyle.OpacityPreset preset,
            double blacknessBalance) {
        Color[] baseDisplay = ConnectionRenderStyle.buildDisplayPalette(baseColors, preset, false);
        double balance = Math.max(0.1, Math.min(2.0, blacknessBalance));
        if (Math.abs(balance - 1.0) < 1e-3) {
            return baseDisplay;
        }
        Color[] adjusted = new Color[baseDisplay.length];
        for (int i = 0; i < baseDisplay.length; i++) {
            Color c = baseDisplay[i];
            int r = c.getRed();
            int g = c.getGreen();
            int b = c.getBlue();
            int a = c.getAlpha();
            if (balance > 1.0) {
                double boost = balance - 1.0; // 0 .. 1
                double rgbFactor = 1.0 - 0.85 * boost;
                r = (int) Math.round(r * rgbFactor);
                g = (int) Math.round(g * rgbFactor);
                b = (int) Math.round(b * rgbFactor);
                a = (int) Math.min(255, Math.round(a + (255 - a) * 0.75 * boost));
            } else {
                double soften = balance; // 0.1 .. 1.0
                r = (int) Math.min(255, Math.round(r + (220 - r) * (1.0 - soften) * 0.5));
                g = (int) Math.min(255, Math.round(g + (220 - g) * (1.0 - soften) * 0.5));
                b = (int) Math.min(255, Math.round(b + (220 - b) * (1.0 - soften) * 0.5));
                a = Math.max(1, (int) Math.round(a * soften));
            }
            adjusted[i] = new Color(
                    Math.max(0, Math.min(255, r)),
                    Math.max(0, Math.min(255, g)),
                    Math.max(0, Math.min(255, b)),
                    Math.max(1, Math.min(255, a)));
        }
        return adjusted;
    }

    public static int computeLegendBandHeight(int plotW, int plotH, boolean includeLegend) {
        if (!includeLegend) {
            return 0;
        }
        double uiScale = Math.max(0.70, Math.min(2.8, Math.min(Math.max(1, plotW), Math.max(1, plotH)) / 700.0));
        int topGap = (int) Math.round(10.0 * uiScale);
        int pad = (int) Math.round(10.0 * uiScale);
        int fontSize = Math.max(9, (int) Math.round(11.0 * uiScale));
        int barH = (int) Math.round(14.0 * uiScale);
        int labelFontSize = Math.max(8, fontSize - 1);
        return topGap + pad + fontSize + (int) Math.round(7.0 * uiScale) + barH + labelFontSize
                + (int) Math.round(10.0 * uiScale) + pad;
    }

    public static void ensureDrawOrderAndPositions(ClusterData data, DrawArea drawArea) {
        if (data == null || data.elements <= 0) {
            return;
        }
        if (drawArea != null) {
            drawArea.prepareData();
            if ((data.draworder == null || data.draworder.length < 1) && data.attractionValues != null) {
                ConnectionRenderStyle style = drawArea.getConnectionRenderStyle();
                data.draworder = ConnectionRenderStyle.binConnections(
                        data.attractionValues,
                        10,
                        style.getScalingMode(),
                        data.pvalue_threshold,
                        data.usescval,
                        data.p2attfactor,
                        data.p2attoffset,
                        data.colorcutoffs);
            }
        }
    }

    /**
     * Fast non-antialiased preview renderer for responsive UI updates in {@link DialogGenerateImage}.
     * Uses integer Bresenham edge rasterization and subsamples huge edge sets (>180k edges).
     */
    public static BufferedImage renderPreviewImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            Color bgColor) {
        return renderPreviewImage(
                data, drawArea, targetW, targetH, baseSymbolSize, blacknessBalance,
                showConnections, showGroups, false, bgColor);
    }

    public static BufferedImage renderPreviewImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor) {
        return renderPreviewImage(
                data, drawArea, targetW, targetH, baseSymbolSize,
                computeAutoOutlineWidth(baseSymbolSize), DEFAULT_OUTLINE_COLOR,
                blacknessBalance, showConnections, showGroups, showLegend, bgColor);
    }

    public static BufferedImage renderPreviewImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor) {
        int plotW = Math.max(1, targetW);
        int plotH = Math.max(1, targetH);
        boolean drawLegend = showConnections && showLegend;
        int legendH = computeLegendBandHeight(plotW, plotH, drawLegend);
        int totalH = plotH + legendH;
        BufferedImage img = new BufferedImage(plotW, totalH, BufferedImage.TYPE_INT_RGB);
        Color background = (bgColor != null) ? bgColor : Color.WHITE;
        int[] pixels = ((java.awt.image.DataBufferInt) img.getRaster().getDataBuffer()).getData();
        java.util.Arrays.fill(pixels, background.getRGB() & 0x00FFFFFF);

        if (data == null || data.elements <= 0 || data.drawarrtmp == null) {
            return img;
        }

        ViewportTransform vt = computeViewportTransform(drawArea, plotW, plotH);

        if (showConnections && data.draworder != null) {
            ConnectionRenderStyle style = (drawArea != null)
                    ? drawArea.getConnectionRenderStyle()
                    : new ConnectionRenderStyle();
            Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                    ? data.colorarr
                    : ConnectionRenderStyle.createDefaultPalette(10);
            int visibleEdges = ConnectionRenderStyle.countVisibleEdges(data.draworder);
            int stride = Math.max(1, visibleEdges / 180_000);
            double effectiveBalance = (stride > 1)
                    ? Math.min(2.0, blacknessBalance * (1.0 + 0.18 * Math.log(stride)))
                    : blacknessBalance;
            Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), effectiveBalance);
            rasterizeEdgesToBuffer(pixels, plotW, plotH, data.draworder, palette, data.drawarrtmp, vt, false, 1.0, stride, false);
        }

        Graphics2D g = img.createGraphics();
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_OFF);
            g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_SPEED);
            g.setClip(0, 0, plotW, plotH);
            drawSymbols(g, data, vt, baseSymbolSize, baseOutlineWidth, outlineColor, showGroups, false);
            g.setClip(null);
            if (drawLegend) {
                drawConnectionLegendJava2D(g, data, drawArea, plotW, plotH, legendH, blacknessBalance, background, false);
            }
        } finally {
            g.dispose();
        }
        return img;
    }

    public static BufferedImage renderToImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            Color bgColor,
            Color dotColor) {
        return renderToImage(
                data, drawArea, targetW, targetH, baseSymbolSize, blacknessBalance,
                showConnections, showGroups, false, bgColor, dotColor);
    }

    public static BufferedImage renderToImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor,
            Color dotColor) {
        return renderToImage(
                data, drawArea, targetW, targetH, baseSymbolSize,
                computeAutoOutlineWidth(baseSymbolSize), DEFAULT_OUTLINE_COLOR,
                blacknessBalance, showConnections, showGroups, showLegend, true, bgColor, dotColor);
    }

    public static BufferedImage renderToImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            boolean transparentBackground,
            Color bgColor,
            Color dotColor) {
        int plotW = Math.max(1, targetW);
        int plotH = Math.max(1, targetH);
        boolean drawLegend = showConnections && showLegend;
        int legendH = computeLegendBandHeight(plotW, plotH, drawLegend);
        int totalH = plotH + legendH;
        BufferedImage img = new BufferedImage(
                plotW, totalH, transparentBackground ? BufferedImage.TYPE_INT_ARGB : BufferedImage.TYPE_INT_RGB);
        Color background = (bgColor != null) ? bgColor : Color.WHITE;
        int[] pixels = ((java.awt.image.DataBufferInt) img.getRaster().getDataBuffer()).getData();
        java.util.Arrays.fill(pixels, transparentBackground ? 0 : (background.getRGB() & 0x00FFFFFF));

        if (data == null || data.elements <= 0 || data.drawarrtmp == null) {
            return img;
        }

        ViewportTransform vt = computeViewportTransform(drawArea, plotW, plotH);

        if (showConnections && data.draworder != null) {
            ConnectionRenderStyle style = (drawArea != null)
                    ? drawArea.getConnectionRenderStyle()
                    : new ConnectionRenderStyle();
            Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                    ? data.colorarr
                    : ConnectionRenderStyle.createDefaultPalette(10);
            Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), blacknessBalance);
            double lineWidth = Math.max(0.85, Math.min(2.2, 0.78 * vt.scale));
            rasterizeEdgesToBuffer(pixels, plotW, plotH, data.draworder, palette, data.drawarrtmp, vt, true, lineWidth, 1,
                    transparentBackground);
        }

        Graphics2D g = img.createGraphics();
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
            g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_QUALITY);
            g.setClip(0, 0, plotW, plotH);
            drawSymbols(g, data, vt, baseSymbolSize, baseOutlineWidth, outlineColor, showGroups, true);
            g.setClip(null);
            if (drawLegend) {
                drawConnectionLegendJava2D(g, data, drawArea, plotW, plotH, legendH, blacknessBalance, background,
                        transparentBackground);
            }
        } finally {
            g.dispose();
        }
        return img;
    }

    private static void drawSymbols(
            Graphics2D g,
            ClusterData data,
            ViewportTransform vt,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            boolean showGroups,
            boolean highQuality) {
        double symbolDiam = Math.max(1.5, baseSymbolSize * vt.scale);
        double radius = symbolDiam * 0.5;
        double scaledOutline = Math.max(0.0, baseOutlineWidth * vt.scale);
        boolean drawOutline = scaledOutline >= 0.05;
        Color strokeCol = (outlineColor != null) ? outlineColor : DEFAULT_OUTLINE_COLOR;
        if (drawOutline) {
            float outlineWidth = (float) scaledOutline;
            g.setStroke(new BasicStroke(outlineWidth, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        }

        boolean[] inVisibleGroup = computeVisibleGroupMembership(data, showGroups);
        Ellipse2D.Double circle = highQuality ? new Ellipse2D.Double() : null;
        int intDiam = Math.max(2, (int) Math.round(symbolDiam));
        int intHalf = intDiam / 2;

        // 1. Draw ungrouped base points in white with configurable outline
        for (int i = 0; i < data.elements; i++) {
            if (inVisibleGroup[i]) {
                continue;
            }
            double cx = vt.toExportX(data.drawarrtmp[i][0]);
            double cy = vt.toExportY(data.drawarrtmp[i][1]);
            if (highQuality) {
                circle.setFrame(cx - radius, cy - radius, symbolDiam, symbolDiam);
                g.setColor(Color.WHITE);
                g.fill(circle);
                if (drawOutline) {
                    g.setColor(strokeCol);
                    g.draw(circle);
                }
            } else {
                int ix = (int) Math.round(cx) - intHalf;
                int iy = (int) Math.round(cy) - intHalf;
                g.setColor(Color.WHITE);
                g.fillOval(ix, iy, intDiam, intDiam);
                if (drawOutline) {
                    g.setColor(strokeCol);
                    g.drawOval(ix, iy, intDiam, intDiam);
                }
            }
        }

        // 2. Draw visible groups from bottom to top (matching WindowEditGroups order: index 0 on top)
        if (showGroups && data.seqgroupsvec != null) {
            for (int gIdx = data.seqgroupsvec.size() - 1; gIdx >= 0; gIdx--) {
                SequenceGroup group = data.seqgroupsvec.elementAt(gIdx);
                if (group == null || group.hide || group.sequences == null) {
                    continue;
                }
                Color fill = (group.color != null) ? group.color : Color.RED;
                boolean isPolygon = group.type != 0
                        && group.polygon != null
                        && group.polygon.length >= 3
                        && group.polygon[2].length > 0
                        && group.polygon[2][0] >= 3;
                double polyScale = isPolygon ? computePolygonScale(group.polygon, radius) : 1.0;
                int polyPts = isPolygon ? group.polygon[2][0] : 0;
                int[] pxInt = (!highQuality && isPolygon) ? new int[polyPts] : null;
                int[] pyInt = (!highQuality && isPolygon) ? new int[polyPts] : null;

                for (int j = group.sequences.length - 1; j >= 0; j--) {
                    int seqIdx = group.sequences[j];
                    if (seqIdx < 0 || seqIdx >= data.elements) {
                        continue;
                    }
                    double cx = vt.toExportX(data.drawarrtmp[seqIdx][0]);
                    double cy = vt.toExportY(data.drawarrtmp[seqIdx][1]);
                    if (!isPolygon) {
                        if (highQuality) {
                            circle.setFrame(cx - radius, cy - radius, symbolDiam, symbolDiam);
                            g.setColor(fill);
                            g.fill(circle);
                            if (drawOutline) {
                                g.setColor(strokeCol);
                                g.draw(circle);
                            }
                        } else {
                            int ix = (int) Math.round(cx) - intHalf;
                            int iy = (int) Math.round(cy) - intHalf;
                            g.setColor(fill);
                            g.fillOval(ix, iy, intDiam, intDiam);
                            if (drawOutline) {
                                g.setColor(strokeCol);
                                g.drawOval(ix, iy, intDiam, intDiam);
                            }
                        }
                    } else if (highQuality) {
                        Path2D.Double path = new Path2D.Double();
                        for (int k = 0; k < polyPts; k++) {
                            double px = cx + group.polygon[0][k] * polyScale;
                            double py = cy + group.polygon[1][k] * polyScale;
                            if (k == 0) {
                                path.moveTo(px, py);
                            } else {
                                path.lineTo(px, py);
                            }
                        }
                        path.closePath();
                        g.setColor(fill);
                        g.fill(path);
                        if (drawOutline) {
                            g.setColor(strokeCol);
                            g.draw(path);
                        }
                    } else {
                        for (int k = 0; k < polyPts; k++) {
                            pxInt[k] = (int) Math.round(cx + group.polygon[0][k] * polyScale);
                            pyInt[k] = (int) Math.round(cy + group.polygon[1][k] * polyScale);
                        }
                        g.setColor(fill);
                        g.fillPolygon(pxInt, pyInt, polyPts);
                        if (drawOutline) {
                            g.setColor(strokeCol);
                            g.drawPolygon(pxInt, pyInt, polyPts);
                        }
                    }
                }
            }
        }
    }

    private static void rasterizeEdgesToBuffer(
            int[] pixels,
            int width,
            int height,
            int[][] drawOrder,
            Color[] palette,
            int[][] drawArr,
            ViewportTransform vt,
            boolean antialiased,
            double lineWidth,
            int stride,
            boolean argb) {
        int step = Math.max(1, stride) * 2;
        int limit = Math.min(drawOrder.length, palette.length);
        boolean doublePass = antialiased && lineWidth >= 1.35;

        for (int b = 0; b < limit; b++) {
            int[] bucket = drawOrder[b];
            if (bucket == null || bucket.length < 2) {
                continue;
            }
            Color col = palette[b];
            int alpha = col.getAlpha();
            if (alpha <= 0) {
                continue;
            }
            int cr = col.getRed();
            int cg = col.getGreen();
            int cb = col.getBlue();

            for (int j = bucket.length - 2; j >= 0; j -= step) {
                int u = bucket[j];
                int v = bucket[j + 1];
                double x0 = vt.toExportX(drawArr[u][0]);
                double y0 = vt.toExportY(drawArr[u][1]);
                double x1 = vt.toExportX(drawArr[v][0]);
                double y1 = vt.toExportY(drawArr[v][1]);

                if ((x0 < 0 && x1 < 0) || (x0 >= width && x1 >= width)
                        || (y0 < 0 && y1 < 0) || (y0 >= height && y1 >= height)) {
                    continue;
                }
                if (antialiased) {
                    drawWuLine(pixels, width, height, x0, y0, x1, y1, cr, cg, cb, alpha, argb);
                    if (doublePass) {
                        if (Math.abs(y1 - y0) > Math.abs(x1 - x0)) {
                            drawWuLine(pixels, width, height, x0 + 0.85, y0, x1 + 0.85, y1, cr, cg, cb, alpha / 2, argb);
                        } else {
                            drawWuLine(pixels, width, height, x0, y0 + 0.85, x1, y1 + 0.85, cr, cg, cb, alpha / 2, argb);
                        }
                    }
                } else {
                    drawFastBresenhamLine(
                            pixels, width, height,
                            (int) Math.round(x0), (int) Math.round(y0),
                            (int) Math.round(x1), (int) Math.round(y1),
                            cr, cg, cb, alpha, argb);
                }
            }
        }
    }

    private static void drawWuLine(
            int[] pixels,
            int width,
            int height,
            double x0,
            double y0,
            double x1,
            double y1,
            int cr,
            int cg,
            int cb,
            int baseAlpha,
            boolean argb) {
        boolean steep = Math.abs(y1 - y0) > Math.abs(x1 - x0);
        if (steep) {
            double t = x0; x0 = y0; y0 = t;
            t = x1; x1 = y1; y1 = t;
        }
        if (x0 > x1) {
            double t = x0; x0 = x1; x1 = t;
            t = y0; y0 = y1; y1 = t;
        }
        double dx = x1 - x0;
        double dy = y1 - y0;
        double gradient = (dx < 1e-6) ? 1.0 : dy / dx;

        double xend = Math.round(x0);
        double yend = y0 + gradient * (xend - x0);
        double xgap = 1.0 - fpart(x0 + 0.5);
        int xpxl1 = (int) xend;
        int ypxl1 = (int) Math.floor(yend);
        if (steep) {
            blendPixel(pixels, width, height, ypxl1, xpxl1, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - fpart(yend)) * xgap), argb);
            blendPixel(pixels, width, height, ypxl1 + 1, xpxl1, cr, cg, cb, (int) Math.round(baseAlpha * fpart(yend) * xgap), argb);
        } else {
            blendPixel(pixels, width, height, xpxl1, ypxl1, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - fpart(yend)) * xgap), argb);
            blendPixel(pixels, width, height, xpxl1, ypxl1 + 1, cr, cg, cb, (int) Math.round(baseAlpha * fpart(yend) * xgap), argb);
        }
        double intery = yend + gradient;

        xend = Math.round(x1);
        yend = y1 + gradient * (xend - x1);
        xgap = fpart(x1 + 0.5);
        int xpxl2 = (int) xend;
        int ypxl2 = (int) Math.floor(yend);
        if (steep) {
            blendPixel(pixels, width, height, ypxl2, xpxl2, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - fpart(yend)) * xgap), argb);
            blendPixel(pixels, width, height, ypxl2 + 1, xpxl2, cr, cg, cb, (int) Math.round(baseAlpha * fpart(yend) * xgap), argb);
        } else {
            blendPixel(pixels, width, height, xpxl2, ypxl2, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - fpart(yend)) * xgap), argb);
            blendPixel(pixels, width, height, xpxl2, ypxl2 + 1, cr, cg, cb, (int) Math.round(baseAlpha * fpart(yend) * xgap), argb);
        }

        if (steep) {
            for (int x = xpxl1 + 1; x < xpxl2; x++) {
                int y = (int) Math.floor(intery);
                double f = intery - y;
                blendPixel(pixels, width, height, y, x, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - f)), argb);
                blendPixel(pixels, width, height, y + 1, x, cr, cg, cb, (int) Math.round(baseAlpha * f), argb);
                intery += gradient;
            }
        } else {
            for (int x = xpxl1 + 1; x < xpxl2; x++) {
                int y = (int) Math.floor(intery);
                double f = intery - y;
                blendPixel(pixels, width, height, x, y, cr, cg, cb, (int) Math.round(baseAlpha * (1.0 - f)), argb);
                blendPixel(pixels, width, height, x, y + 1, cr, cg, cb, (int) Math.round(baseAlpha * f), argb);
                intery += gradient;
            }
        }
    }

    private static void drawFastBresenhamLine(
            int[] pixels,
            int width,
            int height,
            int x0,
            int y0,
            int x1,
            int y1,
            int cr,
            int cg,
            int cb,
            int alpha,
            boolean argb) {
        int dx = Math.abs(x1 - x0);
        int dy = Math.abs(y1 - y0);
        int sx = (x0 < x1) ? 1 : -1;
        int sy = (y0 < y1) ? 1 : -1;
        int err = dx - dy;
        while (true) {
            blendPixel(pixels, width, height, x0, y0, cr, cg, cb, alpha, argb);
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

    private static double fpart(double x) {
        return x - Math.floor(x);
    }

    private static void blendPixel(
            int[] pixels,
            int width,
            int height,
            int x,
            int y,
            int cr,
            int cg,
            int cb,
            int alpha,
            boolean argb) {
        if (x < 0 || x >= width || y < 0 || y >= height || alpha <= 0) {
            return;
        }
        int idx = y * width + x;
        if (!argb) {
            if (alpha >= 255) {
                pixels[idx] = (cr << 16) | (cg << 8) | cb;
                return;
            }
            int inv = 255 - alpha;
            int dst = pixels[idx];
            int dr = (dst >> 16) & 0xFF;
            int dg = (dst >> 8) & 0xFF;
            int db = dst & 0xFF;
            int r = (cr * alpha + dr * inv + 127) / 255;
            int g = (cg * alpha + dg * inv + 127) / 255;
            int b = (cb * alpha + db * inv + 127) / 255;
            pixels[idx] = (r << 16) | (g << 8) | b;
            return;
        }
        if (alpha >= 255) {
            pixels[idx] = (0xFF << 24) | (cr << 16) | (cg << 8) | cb;
            return;
        }
        int dst = pixels[idx];
        int dstA = (dst >>> 24) & 0xFF;
        if (dstA == 0) {
            pixels[idx] = (alpha << 24) | (cr << 16) | (cg << 8) | cb;
            return;
        }
        int dr = (dst >> 16) & 0xFF;
        int dg = (dst >> 8) & 0xFF;
        int db = dst & 0xFF;
        if (dstA == 255) {
            int inv = 255 - alpha;
            int r = (cr * alpha + dr * inv + 127) / 255;
            int g = (cg * alpha + dg * inv + 127) / 255;
            int b = (cb * alpha + db * inv + 127) / 255;
            pixels[idx] = (0xFF << 24) | (r << 16) | (g << 8) | b;
            return;
        }
        int dstWeight = (dstA * (255 - alpha) + 127) / 255;
        int outA = Math.min(255, alpha + dstWeight);
        int r = (cr * alpha + dr * dstWeight + outA / 2) / outA;
        int g = (cg * alpha + dg * dstWeight + outA / 2) / outA;
        int b = (cb * alpha + db * dstWeight + outA / 2) / outA;
        pixels[idx] = (outA << 24) | (r << 16) | (g << 8) | b;
    }

    public static void exportToPng(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            Color bgColor,
            Color dotColor) throws IOException {
        exportToPng(
                file, data, drawArea, targetW, targetH, baseSymbolSize, blacknessBalance,
                showConnections, showGroups, false, bgColor, dotColor);
    }

    public static void exportToPng(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor,
            Color dotColor) throws IOException {
        exportToPng(
                file, data, drawArea, targetW, targetH, baseSymbolSize,
                computeAutoOutlineWidth(baseSymbolSize), DEFAULT_OUTLINE_COLOR,
                blacknessBalance, showConnections, showGroups, showLegend, bgColor, dotColor);
    }

    public static void exportToPng(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor,
            Color dotColor) throws IOException {
        BufferedImage img = renderToImage(
                data, drawArea, targetW, targetH, baseSymbolSize, baseOutlineWidth, outlineColor,
                blacknessBalance, showConnections, showGroups, showLegend, true, bgColor, dotColor);
        ImageIO.write(img, "png", file);
    }

    public static File buildGroupLegendFile(File mainFile) {
        if (mainFile == null) {
            return null;
        }
        return new File(mainFile.getParentFile(), "legend_" + mainFile.getName());
    }

    public static List<SequenceGroup> collectVisibleGroups(ClusterData data) {
        List<SequenceGroup> visible = new ArrayList<SequenceGroup>();
        if (data == null || data.seqgroupsvec == null) {
            return visible;
        }
        for (int gIdx = 0; gIdx < data.seqgroupsvec.size(); gIdx++) {
            SequenceGroup group = data.seqgroupsvec.elementAt(gIdx);
            if (group != null && !group.hide && group.sequences != null && group.sequences.length > 0) {
                visible.add(group);
            }
        }
        return visible;
    }

    public static Font createGroupLegendFont(int fontSizePx) {
        return new Font("Arial", Font.PLAIN, Math.max(10, fontSizePx));
    }

    public static BufferedImage renderGroupLegendToImage(
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            boolean transparentBackground,
            Color bgColor) {
        List<SequenceGroup> groups = collectVisibleGroups(data);
        if (groups.isEmpty()) {
            return null;
        }

        GroupLegendLayout layout = computeGroupLegendLayout(
                groups, drawArea, targetW, targetH, baseSymbolSize, baseOutlineWidth);

        BufferedImage img = new BufferedImage(
                layout.width,
                layout.height,
                transparentBackground ? BufferedImage.TYPE_INT_ARGB : BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        try {
            if (!transparentBackground) {
                Color bg = (bgColor != null) ? bgColor : Color.WHITE;
                g.setColor(bg);
                g.fillRect(0, 0, layout.width, layout.height);
            }
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
            g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_QUALITY);
            g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_FRACTIONALMETRICS, RenderingHints.VALUE_FRACTIONALMETRICS_ON);

            g.setFont(layout.font);
            FontMetrics fm = g.getFontMetrics();
            Color strokeCol = (outlineColor != null) ? outlineColor : DEFAULT_OUTLINE_COLOR;
            Color textCol = chooseLegendTextColor(transparentBackground, bgColor);
            boolean drawOutline = layout.outlineWidth >= 0.05;
            BasicStroke stroke = drawOutline
                    ? new BasicStroke((float) layout.outlineWidth, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND)
                    : null;
            Ellipse2D.Double circle = new Ellipse2D.Double();
            double radius = layout.symbolDiam * 0.5;
            double cx = layout.pad + radius + layout.outlineWidth * 0.5;
            double textX = layout.pad + layout.symbolDiam + layout.outlineWidth + layout.iconTextGap;

            for (int i = 0; i < groups.size(); i++) {
                SequenceGroup group = groups.get(i);
                Color fill = (group.color != null) ? group.color : Color.RED;
                double rowTop = layout.pad + i * (layout.rowHeight + layout.rowGap);
                double cy = rowTop + layout.rowHeight * 0.5;

                circle.setFrame(cx - radius, cy - radius, layout.symbolDiam, layout.symbolDiam);
                g.setColor(fill);
                g.fill(circle);
                if (drawOutline) {
                    g.setStroke(stroke);
                    g.setColor(strokeCol);
                    g.draw(circle);
                }

                String label = formatGroupName(group, i);
                float baselineY = (float) (cy + (fm.getAscent() - fm.getDescent()) * 0.5);
                g.setColor(textCol);
                g.drawString(label, (float) textX, baselineY);
            }
        } finally {
            g.dispose();
        }
        return img;
    }

    public static boolean exportGroupLegendToPng(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            Color bgColor) throws IOException {
        BufferedImage img = renderGroupLegendToImage(
                data, drawArea, targetW, targetH, baseSymbolSize, baseOutlineWidth, outlineColor, true, bgColor);
        if (img == null) {
            return false;
        }
        ImageIO.write(img, "png", file);
        return true;
    }

    public static boolean exportGroupLegendToPdf(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            Color bgColor) throws IOException {
        List<SequenceGroup> groups = collectVisibleGroups(data);
        if (groups.isEmpty()) {
            return false;
        }

        GroupLegendLayout layout = computeGroupLegendLayout(
                groups, drawArea, targetW, targetH, baseSymbolSize, baseOutlineWidth);
        Color background = (bgColor != null) ? bgColor : Color.WHITE;
        VectorPdfExporter pdf = new VectorPdfExporter(layout.width, layout.height, background);

        Color strokeCol = (outlineColor != null) ? outlineColor : DEFAULT_OUTLINE_COLOR;
        Color textCol = chooseLegendTextColor(false, background);
        double outlineW = (layout.outlineWidth >= 0.05) ? layout.outlineWidth : 0.0;
        double radius = layout.symbolDiam * 0.5;
        double cx = layout.pad + radius + outlineW * 0.5;
        double textX = layout.pad + layout.symbolDiam + outlineW + layout.iconTextGap;
        double fontSize = layout.fontSize;

        for (int i = 0; i < groups.size(); i++) {
            SequenceGroup group = groups.get(i);
            Color fill = (group.color != null) ? group.color : Color.RED;
            double rowTop = layout.pad + i * (layout.rowHeight + layout.rowGap);
            double cy = rowTop + layout.rowHeight * 0.5;

            pdf.fillAndStrokeCircle(cx, cy, radius, fill, strokeCol, outlineW);
            String label = formatGroupName(group, i);
            double baselineY = cy + fontSize * 0.34;
            pdf.drawText(label, textX, baselineY, fontSize, textCol);
        }

        pdf.writeTo(file);
        return true;
    }

    private static Color chooseLegendTextColor(boolean transparentBackground, Color bgColor) {
        if (!transparentBackground && bgColor != null) {
            double lum = 0.2126 * bgColor.getRed() + 0.7152 * bgColor.getGreen() + 0.0722 * bgColor.getBlue();
            if (lum < 110.0) {
                return new Color(242, 245, 250);
            }
        }
        return new Color(20, 24, 31);
    }

    private static String formatGroupName(SequenceGroup group, int index) {
        if (group != null && group.name != null && !group.name.trim().isEmpty()) {
            return group.name.trim();
        }
        return "Group " + (index + 1);
    }

    private static GroupLegendLayout computeGroupLegendLayout(
            List<SequenceGroup> groups,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth) {
        int plotW = Math.max(1, targetW);
        int plotH = Math.max(1, targetH);
        ViewportTransform vt = computeViewportTransform(drawArea, plotW, plotH);

        double uiScale = Math.max(1.0, Math.min(4.0, Math.min(plotW, plotH) / 700.0));
        double plotSymbolDiam = Math.max(1.5, baseSymbolSize * vt.scale);
        double symbolDiam = Math.max(plotSymbolDiam, 12.0 * uiScale);

        double plotOutline = Math.max(0.0, baseOutlineWidth * vt.scale);
        double outlineWidth = (baseOutlineWidth <= 0.0)
                ? 0.0
                : Math.max(plotOutline, 1.0 * uiScale);

        int fontSize = Math.max(12, (int) Math.round(Math.max(13.0 * uiScale, symbolDiam * 0.75)));
        Font font = createGroupLegendFont(fontSize);

        BufferedImage measureImg = new BufferedImage(1, 1, BufferedImage.TYPE_INT_ARGB);
        Graphics2D mg = measureImg.createGraphics();
        int maxTextW = 40;
        int textH = fontSize;
        try {
            mg.setRenderingHint(RenderingHints.KEY_FRACTIONALMETRICS, RenderingHints.VALUE_FRACTIONALMETRICS_ON);
            mg.setFont(font);
            FontMetrics fm = mg.getFontMetrics();
            textH = Math.max(fontSize, fm.getHeight());
            for (int i = 0; i < groups.size(); i++) {
                int w = fm.stringWidth(formatGroupName(groups.get(i), i));
                if (w > maxTextW) {
                    maxTextW = w;
                }
            }
        } finally {
            mg.dispose();
        }

        double pad = Math.max(10.0, Math.round(12.0 * uiScale));
        double iconTextGap = Math.max(8.0, Math.round(9.0 * uiScale));
        double rowGap = Math.max(5.0, Math.round(6.0 * uiScale));
        double rowHeight = Math.max(symbolDiam + outlineWidth, textH);

        int n = groups.size();
        int width = (int) Math.ceil(pad + symbolDiam + outlineWidth + iconTextGap + maxTextW + pad + 4.0);
        int height = (int) Math.ceil(pad * 2.0 + n * rowHeight + Math.max(0, n - 1) * rowGap);
        return new GroupLegendLayout(width, height, symbolDiam, outlineWidth, pad, iconTextGap, rowGap, rowHeight, fontSize, font);
    }

    private static final class GroupLegendLayout {
        final int width;
        final int height;
        final double symbolDiam;
        final double outlineWidth;
        final double pad;
        final double iconTextGap;
        final double rowGap;
        final double rowHeight;
        final int fontSize;
        final Font font;

        GroupLegendLayout(
                int width,
                int height,
                double symbolDiam,
                double outlineWidth,
                double pad,
                double iconTextGap,
                double rowGap,
                double rowHeight,
                int fontSize,
                Font font) {
            this.width = width;
            this.height = height;
            this.symbolDiam = symbolDiam;
            this.outlineWidth = outlineWidth;
            this.pad = pad;
            this.iconTextGap = iconTextGap;
            this.rowGap = rowGap;
            this.rowHeight = rowHeight;
            this.fontSize = fontSize;
            this.font = font;
        }
    }

    public static void exportToPdf(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            Color bgColor,
            Color dotColor) throws IOException {
        exportToPdf(
                file, data, drawArea, targetW, targetH, baseSymbolSize, blacknessBalance,
                showConnections, showGroups, false, bgColor, dotColor);
    }

    public static void exportToPdf(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor,
            Color dotColor) throws IOException {
        exportToPdf(
                file, data, drawArea, targetW, targetH, baseSymbolSize,
                computeAutoOutlineWidth(baseSymbolSize), DEFAULT_OUTLINE_COLOR,
                blacknessBalance, showConnections, showGroups, showLegend, bgColor, dotColor);
    }

    public static void exportToPdf(
            File file,
            ClusterData data,
            DrawArea drawArea,
            int targetW,
            int targetH,
            double baseSymbolSize,
            double baseOutlineWidth,
            Color outlineColor,
            double blacknessBalance,
            boolean showConnections,
            boolean showGroups,
            boolean showLegend,
            Color bgColor,
            Color dotColor) throws IOException {
        int plotW = Math.max(1, targetW);
        int plotH = Math.max(1, targetH);
        boolean drawLegend = showConnections && showLegend;
        int legendH = computeLegendBandHeight(plotW, plotH, drawLegend);
        int totalH = plotH + legendH;
        Color background = (bgColor != null) ? bgColor : Color.WHITE;
        VectorPdfExporter pdf = new VectorPdfExporter(plotW, totalH, background);

        if (data != null && data.elements > 0 && data.drawarrtmp != null) {
            ViewportTransform vt = computeViewportTransform(drawArea, plotW, plotH);
            double symbolDiam = Math.max(1.5, baseSymbolSize * vt.scale);
            double radius = symbolDiam * 0.5;
            double scaledOutline = Math.max(0.0, baseOutlineWidth * vt.scale);
            double outlineWidth = (scaledOutline >= 0.05) ? scaledOutline : 0.0;
            Color strokeCol = (outlineColor != null) ? outlineColor : DEFAULT_OUTLINE_COLOR;

            if (showConnections && data.draworder != null) {
                ConnectionRenderStyle style = (drawArea != null)
                        ? drawArea.getConnectionRenderStyle()
                        : new ConnectionRenderStyle();
                Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                        ? data.colorarr
                        : ConnectionRenderStyle.createDefaultPalette(10);
                Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), blacknessBalance);
                pdf.setLineWidth(Math.max(0.45, Math.min(2.0, 0.75 * vt.scale)));
                int[][] drawArr = data.drawarrtmp;
                int limit = Math.min(data.draworder.length, palette.length);
                for (int b = 0; b < limit; b++) {
                    int[] bucket = data.draworder[b];
                    if (bucket == null || bucket.length < 2) {
                        continue;
                    }
                    Color col = palette[b];
                    pdf.setAlpha(col.getAlpha() / 255.0);
                    pdf.setStrokeColor(col);
                    for (int j = bucket.length - 2; j >= 0; j -= 2) {
                        int u = bucket[j];
                        int v = bucket[j + 1];
                        pdf.drawLine(
                                vt.toExportX(drawArr[u][0]),
                                vt.toExportY(drawArr[u][1]),
                                vt.toExportX(drawArr[v][0]),
                                vt.toExportY(drawArr[v][1]));
                    }
                }
            }

            boolean[] inVisibleGroup = computeVisibleGroupMembership(data, showGroups);
            // 1. Draw ungrouped base points in white with configurable outline
            for (int i = 0; i < data.elements; i++) {
                if (inVisibleGroup[i]) {
                    continue;
                }
                double cx = vt.toExportX(data.drawarrtmp[i][0]);
                double cy = vt.toExportY(data.drawarrtmp[i][1]);
                pdf.fillAndStrokeCircle(cx, cy, radius, Color.WHITE, strokeCol, outlineWidth);
            }

            if (showGroups && data.seqgroupsvec != null) {
                for (int gIdx = data.seqgroupsvec.size() - 1; gIdx >= 0; gIdx--) {
                    SequenceGroup group = data.seqgroupsvec.elementAt(gIdx);
                    if (group == null || group.hide || group.sequences == null) {
                        continue;
                    }
                    Color fill = (group.color != null) ? group.color : Color.RED;
                    boolean isPolygon = group.type != 0
                            && group.polygon != null
                            && group.polygon.length >= 3
                            && group.polygon[2].length > 0
                            && group.polygon[2][0] >= 3;
                    int polyPts = isPolygon ? group.polygon[2][0] : 0;
                    double polyScale = isPolygon ? computePolygonScale(group.polygon, radius) : 1.0;
                    double[] xs = isPolygon ? new double[polyPts] : null;
                    double[] ys = isPolygon ? new double[polyPts] : null;

                    for (int j = group.sequences.length - 1; j >= 0; j--) {
                        int seqIdx = group.sequences[j];
                        if (seqIdx < 0 || seqIdx >= data.elements) {
                            continue;
                        }
                        double cx = vt.toExportX(data.drawarrtmp[seqIdx][0]);
                        double cy = vt.toExportY(data.drawarrtmp[seqIdx][1]);
                        if (!isPolygon) {
                            pdf.fillAndStrokeCircle(cx, cy, radius, fill, strokeCol, outlineWidth);
                        } else {
                            for (int k = 0; k < polyPts; k++) {
                                xs[k] = cx + group.polygon[0][k] * polyScale;
                                ys[k] = cy + group.polygon[1][k] * polyScale;
                            }
                            pdf.fillAndStrokePolygon(xs, ys, polyPts, fill, strokeCol, outlineWidth);
                        }
                    }
                }
            }
            if (drawLegend) {
                drawConnectionLegendPdf(pdf, data, drawArea, plotW, plotH, legendH, blacknessBalance, background);
            }
        }

        pdf.writeTo(file);
    }

    private static void drawConnectionLegendJava2D(
            Graphics2D g,
            ClusterData data,
            DrawArea drawArea,
            int plotW,
            int plotH,
            int legendH,
            double blacknessBalance,
            Color bgColor,
            boolean transparentBg) {
        ConnectionRenderStyle style = (drawArea != null)
                ? drawArea.getConnectionRenderStyle()
                : new ConnectionRenderStyle();
        Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                ? data.colorarr
                : ConnectionRenderStyle.createDefaultPalette(10);
        Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), blacknessBalance);
        int bins = palette.length;
        ConnectionRenderStyle.LegendInfo legend = ConnectionRenderStyle.computeLegendInfo(
                data.attractionValues, bins, style.getScalingMode(), data.pvalue_threshold,
                data.usescval, data.p2attfactor, data.p2attoffset, data.colorcutoffs);

        double uiScale = Math.max(0.70, Math.min(2.8, Math.min(plotW, plotH) / 700.0));
        int topGap = (int) Math.round(10.0 * uiScale);
        int pad = (int) Math.round(10.0 * uiScale);
        int fontSize = Math.max(9, (int) Math.round(11.0 * uiScale));
        int barH = (int) Math.round(14.0 * uiScale);
        int margin = (int) Math.round(16.0 * uiScale);
        int boxW = Math.max(120, Math.min(plotW - 2 * margin, (int) Math.round(Math.max(420.0 * uiScale, plotW * 0.62))));
        int boxH = Math.max(30, legendH - topGap);
        int bx = (plotW - boxW) / 2;
        int by = plotH + topGap / 2;

        g.setStroke(new BasicStroke((float) Math.max(0.8, uiScale)));
        if (!transparentBg) {
            g.setColor(bgColor);
            g.fillRect(0, plotH, plotW, legendH);
        }
        g.setColor(transparentBg ? new Color(185, 190, 200, 180) : new Color(205, 210, 218));
        g.drawLine(0, plotH, plotW, plotH);

        g.setColor(transparentBg ? new Color(252, 253, 255, 245) : new Color(250, 251, 253));
        g.fillRoundRect(bx, by, boxW, boxH, (int) Math.round(8 * uiScale), (int) Math.round(8 * uiScale));
        g.setColor(new Color(185, 190, 200));
        g.drawRoundRect(bx, by, boxW, boxH, (int) Math.round(8 * uiScale), (int) Math.round(8 * uiScale));

        g.setFont(new java.awt.Font("SansSerif", java.awt.Font.BOLD, fontSize));
        g.setColor(new Color(30, 35, 42));
        int titleY = by + pad + fontSize;
        g.drawString(legend.title, bx + pad, titleY);

        int barX = bx + pad;
        int barY = titleY + (int) Math.round(7.0 * uiScale);
        int barW = boxW - pad * 2;
        double swW = (double) barW / Math.max(1, bins);
        for (int i = 0; i < bins; i++) {
            int sx = barX + (int) Math.round(i * swW);
            int ex = barX + (int) Math.round((i + 1) * swW);
            g.setColor(bgColor);
            g.fillRect(sx, barY, Math.max(1, ex - sx), barH);
            g.setColor(palette[i]);
            g.fillRect(sx, barY, Math.max(1, ex - sx), barH);
        }
        g.setColor(new Color(110, 115, 125));
        g.drawRect(barX, barY, barW, barH);

        g.setFont(new java.awt.Font("SansSerif", java.awt.Font.PLAIN, Math.max(8, fontSize - 1)));
        java.awt.FontMetrics fm = g.getFontMetrics();
        int tickH = Math.max(3, (int) Math.round(4.0 * uiScale));
        int labelY = barY + barH + tickH + fontSize;
        int lastDrawnRight = Integer.MIN_VALUE;
        for (int i = 0; i <= bins; i++) {
            int tx = barX + (int) Math.round(i * swW);
            g.setColor(new Color(120, 125, 135));
            g.drawLine(tx, barY + barH, tx, barY + barH + tickH);
            String txt = legend.boundaryLabels[i];
            if (txt == null || txt.isEmpty()) {
                continue;
            }
            int tw = fm.stringWidth(txt);
            int drawX = (i == 0) ? tx : (i == bins ? tx - tw : tx - tw / 2);
            if (drawX >= lastDrawnRight + (int) Math.round(8.0 * uiScale)) {
                g.setColor(new Color(45, 50, 58));
                g.drawString(txt, drawX, labelY);
                lastDrawnRight = drawX + tw;
            }
        }
    }

    private static void drawConnectionLegendPdf(
            VectorPdfExporter pdf,
            ClusterData data,
            DrawArea drawArea,
            int plotW,
            int plotH,
            int legendH,
            double blacknessBalance,
            Color bgColor) {
        ConnectionRenderStyle style = (drawArea != null)
                ? drawArea.getConnectionRenderStyle()
                : new ConnectionRenderStyle();
        Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                ? data.colorarr
                : ConnectionRenderStyle.createDefaultPalette(10);
        Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), blacknessBalance);
        int bins = palette.length;
        ConnectionRenderStyle.LegendInfo legend = ConnectionRenderStyle.computeLegendInfo(
                data.attractionValues, bins, style.getScalingMode(), data.pvalue_threshold,
                data.usescval, data.p2attfactor, data.p2attoffset, data.colorcutoffs);

        double uiScale = Math.max(0.70, Math.min(2.8, Math.min(plotW, plotH) / 700.0));
        double topGap = 10.0 * uiScale;
        double pad = 10.0 * uiScale;
        double fontSize = Math.max(9.0, 11.0 * uiScale);
        double barH = 14.0 * uiScale;
        double margin = 16.0 * uiScale;
        double boxW = Math.max(120.0, Math.min(plotW - 2.0 * margin, Math.max(420.0 * uiScale, plotW * 0.62)));
        double boxH = Math.max(30.0, legendH - topGap);
        double bx = (plotW - boxW) * 0.5;
        double by = plotH + topGap * 0.5;

        pdf.fillRect(0, plotH, plotW, legendH, bgColor);
        pdf.setAlpha(1.0);
        pdf.setStrokeColor(new Color(205, 210, 218));
        pdf.setLineWidth(Math.max(0.6, 0.9 * uiScale));
        pdf.drawLine(0, plotH, plotW, plotH);

        pdf.fillRect(bx, by, boxW, boxH, new Color(250, 251, 253));
        pdf.strokeRect(bx, by, boxW, boxH, new Color(185, 190, 200), Math.max(0.6, 0.9 * uiScale));

        double titleY = by + pad + fontSize;
        pdf.drawText(legend.title, bx + pad, titleY, fontSize, new Color(30, 35, 42));

        double barX = bx + pad;
        double barY = titleY + 7.0 * uiScale;
        double barW = boxW - pad * 2;
        double swW = barW / Math.max(1, bins);
        for (int i = 0; i < bins; i++) {
            double sx = barX + i * swW;
            pdf.fillRect(sx, barY, swW, barH, bgColor);
            pdf.fillRect(sx, barY, swW, barH, palette[i]);
        }
        pdf.strokeRect(barX, barY, barW, barH, new Color(110, 115, 125), Math.max(0.5, 0.75 * uiScale));

        double tickH = Math.max(3.0, 4.0 * uiScale);
        double labelSize = Math.max(8.0, fontSize - 1.0);
        double labelY = barY + barH + tickH + fontSize;
        double lastRight = -1e9;
        for (int i = 0; i <= bins; i++) {
            double tx = barX + i * swW;
            pdf.setAlpha(1.0);
            pdf.setStrokeColor(new Color(120, 125, 135));
            pdf.setLineWidth(Math.max(0.5, 0.75 * uiScale));
            pdf.drawLine(tx, barY + barH, tx, barY + barH + tickH);
            String txt = legend.boundaryLabels[i];
            if (txt == null || txt.isEmpty()) {
                continue;
            }
            double approxW = txt.length() * labelSize * 0.55;
            double drawX = (i == 0) ? tx : (i == bins ? tx - approxW : tx - approxW * 0.5);
            if (drawX >= lastRight + 7.0 * uiScale) {
                pdf.drawText(txt, drawX, labelY, labelSize, new Color(45, 50, 58));
                lastRight = drawX + approxW;
            }
        }
    }

    static ViewportTransform computeViewportTransform(DrawArea drawArea, int targetW, int targetH) {
        int viewW = 800;
        int viewH = 600;
        int tx = 0;
        int ty = 0;
        if (drawArea != null) {
            if (drawArea.getWidth() > 0 && drawArea.getHeight() > 0) {
                viewW = drawArea.getWidth();
                if (drawArea.isStereoMode()) {
                    viewW = Math.max(1, viewW / 2);
                }
                viewH = drawArea.getHeight();
            }
            tx = drawArea.xTranslate;
            ty = drawArea.yTranslate;
        }
        double scale = Math.min((double) targetW / viewW, (double) targetH / viewH);
        double padX = (targetW - viewW * scale) * 0.5;
        double padY = (targetH - viewH * scale) * 0.5;
        return new ViewportTransform(viewW, viewH, tx, ty, scale, padX, padY);
    }

    private static boolean[] computeVisibleGroupMembership(ClusterData data, boolean showGroups) {
        boolean[] membership = new boolean[data.elements];
        if (!showGroups || data.seqgroupsvec == null) {
            return membership;
        }
        for (int gIdx = data.seqgroupsvec.size() - 1; gIdx >= 0; gIdx--) {
            SequenceGroup group = data.seqgroupsvec.elementAt(gIdx);
            if (group == null || group.hide || group.sequences == null) {
                continue;
            }
            for (int j = 0; j < group.sequences.length; j++) {
                int idx = group.sequences[j];
                if (idx >= 0 && idx < membership.length) {
                    membership[idx] = true;
                }
            }
        }
        return membership;
    }

    private static double computePolygonScale(int[][] polygon, double targetRadius) {
        int n = polygon[2][0];
        double maxR = 1.0;
        for (int k = 0; k < n; k++) {
            double r = Math.hypot(polygon[0][k], polygon[1][k]);
            if (r > maxR) {
                maxR = r;
            }
        }
        return targetRadius / maxR;
    }

    static final class ViewportTransform {
        final int viewW;
        final int viewH;
        final int tx;
        final int ty;
        final double scale;
        final double padX;
        final double padY;

        ViewportTransform(int viewW, int viewH, int tx, int ty, double scale, double padX, double padY) {
            this.viewW = viewW;
            this.viewH = viewH;
            this.tx = tx;
            this.ty = ty;
            this.scale = scale;
            this.padX = padX;
            this.padY = padY;
        }

        double toExportX(int drawX) {
            return padX + (drawX + tx) * scale;
        }

        double toExportY(int drawY) {
            return padY + (drawY + ty) * scale;
        }
    }
}
