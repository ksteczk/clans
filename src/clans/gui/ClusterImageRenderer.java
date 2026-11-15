package clans.gui;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;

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
                        style.isAutoScaleToThreshold(),
                        style.isPowerCompression(),
                        data.pvalue_threshold,
                        data.usescval,
                        data.p2attfactor,
                        data.p2attoffset,
                        data.colorcutoffs);
            }
        }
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
        int w = Math.max(1, targetW);
        int h = Math.max(1, targetH);
        BufferedImage img = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
            g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_QUALITY);

            Color background = (bgColor != null) ? bgColor : Color.WHITE;
            Color defaultDot = (dotColor != null) ? dotColor : Color.BLACK;
            g.setColor(background);
            g.fillRect(0, 0, w, h);

            if (data == null || data.elements <= 0 || data.drawarrtmp == null) {
                return img;
            }

            ViewportTransform vt = computeViewportTransform(drawArea, w, h);
            double symbolDiam = Math.max(1.5, baseSymbolSize * vt.scale);
            float outlineWidth = (float) Math.max(0.6, Math.min(2.2, symbolDiam * 0.12));

            if (showConnections && data.draworder != null) {
                ConnectionRenderStyle style = (drawArea != null)
                        ? drawArea.getConnectionRenderStyle()
                        : new ConnectionRenderStyle();
                Color[] baseColors = (data.colorarr != null && data.colorarr.length > 0)
                        ? data.colorarr
                        : ConnectionRenderStyle.createDefaultPalette(10);
                Color[] palette = computeBalancedPalette(baseColors, style.getOpacityPreset(), blacknessBalance);
                float lineWidth = (float) Math.max(0.55, Math.min(2.0, 0.75 * vt.scale));
                g.setStroke(new BasicStroke(lineWidth, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));

                Line2D.Double line = new Line2D.Double();
                int[][] drawArr = data.drawarrtmp;
                int limit = Math.min(data.draworder.length, palette.length);
                for (int b = 0; b < limit; b++) {
                    int[] bucket = data.draworder[b];
                    if (bucket == null || bucket.length < 2) {
                        continue;
                    }
                    g.setColor(palette[b]);
                    for (int j = bucket.length - 2; j >= 0; j -= 2) {
                        int u = bucket[j];
                        int v = bucket[j + 1];
                        double x0 = vt.toExportX(drawArr[u][0]);
                        double y0 = vt.toExportY(drawArr[u][1]);
                        double x1 = vt.toExportX(drawArr[v][0]);
                        double y1 = vt.toExportY(drawArr[v][1]);
                        line.setLine(x0, y0, x1, y1);
                        g.draw(line);
                    }
                }
            }

            boolean[] inVisibleGroup = computeVisibleGroupMembership(data, showGroups);
            BasicStroke outlineStroke = new BasicStroke(outlineWidth, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND);
            Ellipse2D.Double circle = new Ellipse2D.Double();
            double radius = symbolDiam * 0.5;

            // 1. Draw ungrouped base points
            for (int i = 0; i < data.elements; i++) {
                if (inVisibleGroup[i]) {
                    continue;
                }
                double cx = vt.toExportX(data.drawarrtmp[i][0]);
                double cy = vt.toExportY(data.drawarrtmp[i][1]);
                circle.setFrame(cx - radius, cy - radius, symbolDiam, symbolDiam);
                g.setColor(defaultDot);
                g.fill(circle);
                g.setColor(Color.BLACK);
                g.setStroke(outlineStroke);
                g.draw(circle);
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

                    for (int j = group.sequences.length - 1; j >= 0; j--) {
                        int seqIdx = group.sequences[j];
                        if (seqIdx < 0 || seqIdx >= data.elements) {
                            continue;
                        }
                        double cx = vt.toExportX(data.drawarrtmp[seqIdx][0]);
                        double cy = vt.toExportY(data.drawarrtmp[seqIdx][1]);
                        if (!isPolygon) {
                            circle.setFrame(cx - radius, cy - radius, symbolDiam, symbolDiam);
                            g.setColor(fill);
                            g.fill(circle);
                            g.setColor(Color.BLACK);
                            g.setStroke(outlineStroke);
                            g.draw(circle);
                        } else {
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
                            g.setColor(Color.BLACK);
                            g.setStroke(outlineStroke);
                            g.draw(path);
                        }
                    }
                }
            }
        } finally {
            g.dispose();
        }
        return img;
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
        BufferedImage img = renderToImage(
                data, drawArea, targetW, targetH, baseSymbolSize, blacknessBalance,
                showConnections, showGroups, bgColor, dotColor);
        ImageIO.write(img, "png", file);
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
        int w = Math.max(1, targetW);
        int h = Math.max(1, targetH);
        Color background = (bgColor != null) ? bgColor : Color.WHITE;
        Color defaultDot = (dotColor != null) ? dotColor : Color.BLACK;
        VectorPdfExporter pdf = new VectorPdfExporter(w, h, background);

        if (data != null && data.elements > 0 && data.drawarrtmp != null) {
            ViewportTransform vt = computeViewportTransform(drawArea, w, h);
            double symbolDiam = Math.max(1.5, baseSymbolSize * vt.scale);
            double radius = symbolDiam * 0.5;
            double outlineWidth = Math.max(0.5, Math.min(2.2, symbolDiam * 0.12));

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
            for (int i = 0; i < data.elements; i++) {
                if (inVisibleGroup[i]) {
                    continue;
                }
                double cx = vt.toExportX(data.drawarrtmp[i][0]);
                double cy = vt.toExportY(data.drawarrtmp[i][1]);
                pdf.fillAndStrokeCircle(cx, cy, radius, defaultDot, Color.BLACK, outlineWidth);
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
                            pdf.fillAndStrokeCircle(cx, cy, radius, fill, Color.BLACK, outlineWidth);
                        } else {
                            for (int k = 0; k < polyPts; k++) {
                                xs[k] = cx + group.polygon[0][k] * polyScale;
                                ys[k] = cy + group.polygon[1][k] * polyScale;
                            }
                            pdf.fillAndStrokePolygon(xs, ys, polyPts, fill, Color.BLACK, outlineWidth);
                        }
                    }
                }
            }
        }

        pdf.writeTo(file);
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
