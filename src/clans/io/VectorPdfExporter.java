package clans.io;

import java.awt.Color;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.zip.DeflaterOutputStream;

/**
 * Lightweight pure-Java vector PDF 1.4 exporter supporting alpha transparency (ExtGState),
 * antialiased vector lines, circles, polygons, batched line paths, and Flate-compressed streams.
 */
public final class VectorPdfExporter {

    private static final double KAPPA = 0.5522847498307936;
    private static final int LINE_BATCH_SIZE = 512;

    private final double width;
    private final double height;
    private final StringBuilder stream = new StringBuilder(65536);
    private final Map<Integer, String> alphaStates = new LinkedHashMap<>();
    private String currentAlphaName = null;
    private int lastStrokeRgb = -1;
    private int lastFillRgb = -1;
    private double lastLineWidth = -1.0;
    private int batchedLineCount = 0;

    public VectorPdfExporter(double width, double height, Color background) {
        this.width = Math.max(1.0, width);
        this.height = Math.max(1.0, height);
        if (background != null) {
            setFillColor(background);
            appendFixed2(stream, 0).append(' ');
            appendFixed2(stream, 0).append(' ');
            appendFixed2(stream, this.width).append(' ');
            appendFixed2(stream, this.height).append(" re f\n");
        }
        stream.append("1 J 1 j\n"); // round line cap and round join
    }

    private void flushLineBatch() {
        if (batchedLineCount > 0) {
            stream.append("S\n");
            batchedLineCount = 0;
        }
    }

    public void setAlpha(double alpha) {
        int quantized = Math.max(0, Math.min(255, (int) Math.round(alpha * 255.0)));
        String name = alphaStates.computeIfAbsent(quantized, k -> "GS" + alphaStates.size());
        if (!name.equals(currentAlphaName)) {
            flushLineBatch();
            stream.append('/').append(name).append(" gs\n");
            currentAlphaName = name;
        }
    }

    public void setLineWidth(double lineWidth) {
        double w = Math.max(0.1, lineWidth);
        if (Math.abs(w - lastLineWidth) > 1e-4) {
            flushLineBatch();
            appendFixed2(stream, w).append(" w\n");
            lastLineWidth = w;
        }
    }

    public void setStrokeColor(Color c) {
        int rgb = c.getRGB() & 0x00FFFFFF;
        if (rgb != lastStrokeRgb) {
            flushLineBatch();
            appendFixed3(stream, c.getRed() / 255.0).append(' ');
            appendFixed3(stream, c.getGreen() / 255.0).append(' ');
            appendFixed3(stream, c.getBlue() / 255.0).append(" RG\n");
            lastStrokeRgb = rgb;
        }
    }

    public void setFillColor(Color c) {
        int rgb = c.getRGB() & 0x00FFFFFF;
        if (rgb != lastFillRgb) {
            flushLineBatch();
            appendFixed3(stream, c.getRed() / 255.0).append(' ');
            appendFixed3(stream, c.getGreen() / 255.0).append(' ');
            appendFixed3(stream, c.getBlue() / 255.0).append(" rg\n");
            lastFillRgb = rgb;
        }
    }

    public void drawLine(double x1, double y1, double x2, double y2) {
        if (Math.abs(x2 - x1) < 0.02 && Math.abs(y2 - y1) < 0.02) {
            return;
        }
        appendFixed2(stream, x1).append(' ');
        appendFixed2(stream, toPdfY(y1)).append(" m ");
        appendFixed2(stream, x2).append(' ');
        appendFixed2(stream, toPdfY(y2)).append(" l\n");
        batchedLineCount++;
        if (batchedLineCount >= LINE_BATCH_SIZE) {
            flushLineBatch();
        }
    }

    public void fillAndStrokeCircle(
            double cx,
            double cy,
            double radius,
            Color fill,
            Color stroke,
            double strokeWidth) {
        if (radius <= 0) {
            return;
        }
        flushLineBatch();
        double py = toPdfY(cy);
        double k = radius * KAPPA;
        setAlpha(fill.getAlpha() / 255.0);
        setFillColor(fill);
        boolean hasStroke = stroke != null && strokeWidth > 0.0;
        if (hasStroke) {
            setStrokeColor(stroke);
            setLineWidth(strokeWidth);
        }

        appendCoordPair(cx + radius, py, " m\n");
        appendCubic(cx + radius, py + k, cx + k, py + radius, cx, py + radius);
        appendCubic(cx - k, py + radius, cx - radius, py + k, cx - radius, py);
        appendCubic(cx - radius, py - k, cx - k, py - radius, cx, py - radius);
        appendCubic(cx + k, py - radius, cx + radius, py - k, cx + radius, py);
        stream.append(hasStroke ? "B\n" : "f\n");
    }

    private void appendCoordPair(double x, double y, String suffix) {
        appendFixed2(stream, x);
        stream.append(' ');
        appendFixed2(stream, y);
        stream.append(suffix);
    }

    private void appendCubic(double x1, double y1, double x2, double y2, double x3, double y3) {
        appendFixed2(stream, x1);
        stream.append(' ');
        appendFixed2(stream, y1);
        stream.append(' ');
        appendFixed2(stream, x2);
        stream.append(' ');
        appendFixed2(stream, y2);
        stream.append(' ');
        appendFixed2(stream, x3);
        stream.append(' ');
        appendFixed2(stream, y3);
        stream.append(" c\n");
    }

    public void fillAndStrokePolygon(
            double[] xs,
            double[] ys,
            int n,
            Color fill,
            Color stroke,
            double strokeWidth) {
        if (n < 3) {
            return;
        }
        flushLineBatch();
        setAlpha(fill.getAlpha() / 255.0);
        setFillColor(fill);
        boolean hasStroke = stroke != null && strokeWidth > 0.0;
        if (hasStroke) {
            setStrokeColor(stroke);
            setLineWidth(strokeWidth);
        }

        appendCoordPair(xs[0], toPdfY(ys[0]), " m ");
        for (int i = 1; i < n; i++) {
            appendCoordPair(xs[i], toPdfY(ys[i]), " l ");
        }
        stream.append(hasStroke ? "h B\n" : "h f\n");
    }

    public void fillRect(double x, double y, double w, double h, Color fill) {
        if (w <= 0 || h <= 0) {
            return;
        }
        flushLineBatch();
        setAlpha(fill.getAlpha() / 255.0);
        setFillColor(fill);
        appendFixed2(stream, x);
        stream.append(' ');
        appendFixed2(stream, toPdfY(y + h));
        stream.append(' ');
        appendFixed2(stream, w);
        stream.append(' ');
        appendFixed2(stream, h);
        stream.append(" re f\n");
    }

    public void strokeRect(double x, double y, double w, double h, Color stroke, double strokeWidth) {
        if (w <= 0 || h <= 0) {
            return;
        }
        flushLineBatch();
        setAlpha(stroke.getAlpha() / 255.0);
        setStrokeColor(stroke);
        setLineWidth(strokeWidth);
        appendFixed2(stream, x);
        stream.append(' ');
        appendFixed2(stream, toPdfY(y + h));
        stream.append(' ');
        appendFixed2(stream, w);
        stream.append(' ');
        appendFixed2(stream, h);
        stream.append(" re S\n");
    }

    public void drawText(String text, double x, double y, double fontSize, Color color) {
        if (text == null || text.isEmpty()) {
            return;
        }
        flushLineBatch();
        setAlpha(color.getAlpha() / 255.0);
        setFillColor(color);
        stream.append("BT /F1 ");
        appendFixed2(stream, fontSize);
        stream.append(" Tf ");
        appendFixed2(stream, x);
        stream.append(' ');
        appendFixed2(stream, toPdfY(y));
        stream.append(" Td (");
        for (int i = 0; i < text.length(); i++) {
            char ch = text.charAt(i);
            if (ch == '(' || ch == ')' || ch == '\\') {
                stream.append('\\');
            }
            if (ch >= 32 && ch <= 126) {
                stream.append(ch);
            } else {
                stream.append(' ');
            }
        }
        stream.append(") Tj ET\n");
    }

    public void writeTo(File file) throws IOException {
        flushLineBatch();
        byte[] rawContent = stream.toString().getBytes(StandardCharsets.US_ASCII);
        ByteArrayOutputStream compressed = new ByteArrayOutputStream();
        try (DeflaterOutputStream deflater = new DeflaterOutputStream(compressed)) {
            deflater.write(rawContent);
        }
        byte[] contentBytes = compressed.toByteArray();

        List<byte[]> objects = new ArrayList<>();
        objects.add("<< /Type /Catalog /Pages 2 0 R >>".getBytes(StandardCharsets.US_ASCII));
        objects.add("<< /Type /Pages /Kids [3 0 R] /Count 1 >>".getBytes(StandardCharsets.US_ASCII));

        StringBuilder extDict = new StringBuilder();
        int gsObjId = 6;
        List<byte[]> gsObjects = new ArrayList<>();
        for (Map.Entry<Integer, String> entry : alphaStates.entrySet()) {
            double a = entry.getKey() / 255.0;
            extDict.append('/').append(entry.getValue()).append(' ').append(gsObjId).append(" 0 R ");
            String gsBody = String.format(Locale.ROOT, "<< /Type /ExtGState /ca %.4f /CA %.4f >>", a, a);
            gsObjects.add(gsBody.getBytes(StandardCharsets.US_ASCII));
            gsObjId++;
        }

        String pageObj = String.format(
                Locale.ROOT,
                "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %.3f %.3f] /Resources << /Font << /F1 5 0 R >> /ExtGState << %s>> >> /Contents 4 0 R >>",
                width, height, extDict.toString());
        objects.add(pageObj.getBytes(StandardCharsets.US_ASCII));

        ByteArrayOutputStream contentObj = new ByteArrayOutputStream();
        byte[] header = ("<< /Length " + contentBytes.length + " /Filter /FlateDecode >>\nstream\n")
                .getBytes(StandardCharsets.US_ASCII);
        contentObj.write(header);
        contentObj.write(contentBytes);
        contentObj.write("\nendstream".getBytes(StandardCharsets.US_ASCII));
        objects.add(contentObj.toByteArray());

        // 5: Standard Type1 Helvetica font for vector legend labels
        objects.add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".getBytes(StandardCharsets.US_ASCII));

        objects.addAll(gsObjects);

        try (FileOutputStream out = new FileOutputStream(file)) {
            out.write("%PDF-1.4\n%\u00E2\u00E3\u00CF\u00D3\n".getBytes(StandardCharsets.ISO_8859_1));
            long offset = 15;
            List<Long> offsets = new ArrayList<>(objects.size());
            for (int i = 0; i < objects.size(); i++) {
                offsets.add(offset);
                byte[] prefix = ((i + 1) + " 0 obj\n").getBytes(StandardCharsets.US_ASCII);
                byte[] suffix = "\nendobj\n".getBytes(StandardCharsets.US_ASCII);
                byte[] body = objects.get(i);
                out.write(prefix);
                out.write(body);
                out.write(suffix);
                offset += prefix.length + body.length + suffix.length;
            }
            long xrefOffset = offset;
            StringBuilder xref = new StringBuilder();
            xref.append("xref\n0 ").append(objects.size() + 1).append('\n');
            xref.append("0000000000 65535 f \n");
            for (Long off : offsets) {
                xref.append(String.format(Locale.ROOT, "%010d 00000 n \n", off));
            }
            xref.append("trailer\n<< /Size ").append(objects.size() + 1).append(" /Root 1 0 R >>\n");
            xref.append("startxref\n").append(xrefOffset).append("\n%%EOF\n");
            out.write(xref.toString().getBytes(StandardCharsets.US_ASCII));
        }
    }

    private double toPdfY(double y) {
        return height - y;
    }

    private static StringBuilder appendFixed2(StringBuilder sb, double val) {
        long scaled = Math.round(val * 100.0);
        if (scaled < 0) {
            sb.append('-');
            scaled = -scaled;
        }
        long whole = scaled / 100L;
        long frac = scaled % 100L;
        sb.append(whole);
        if (frac != 0L) {
            sb.append('.');
            if (frac < 10L) {
                sb.append('0');
            }
            sb.append(frac);
        }
        return sb;
    }

    private static StringBuilder appendFixed3(StringBuilder sb, double val) {
        long scaled = Math.round(val * 1000.0);
        if (scaled < 0) {
            sb.append('-');
            scaled = -scaled;
        }
        long whole = scaled / 1000L;
        long frac = scaled % 1000L;
        sb.append(whole);
        if (frac != 0L) {
            sb.append('.');
            if (frac < 100L) {
                sb.append('0');
            }
            if (frac < 10L) {
                sb.append('0');
            }
            sb.append(frac);
        }
        return sb;
    }
}
