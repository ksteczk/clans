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
 * antialiased vector lines, circles, polygons, and Flate-compressed content streams.
 */
public final class VectorPdfExporter {

    private static final double KAPPA = 0.5522847498307936;

    private final double width;
    private final double height;
    private final StringBuilder stream = new StringBuilder(65536);
    private final Map<Integer, String> alphaStates = new LinkedHashMap<>();
    private String currentAlphaName = null;
    private int lastStrokeRgb = -1;
    private int lastFillRgb = -1;
    private double lastLineWidth = -1.0;

    public VectorPdfExporter(double width, double height, Color background) {
        this.width = Math.max(1.0, width);
        this.height = Math.max(1.0, height);
        if (background != null) {
            setFillColor(background);
            stream.append(fmt(0)).append(' ').append(fmt(0)).append(' ')
                  .append(fmt(this.width)).append(' ').append(fmt(this.height))
                  .append(" re f\n");
        }
        stream.append("1 J 1 j\n"); // round line cap and round join
    }

    public void setAlpha(double alpha) {
        int quantized = Math.max(0, Math.min(255, (int) Math.round(alpha * 255.0)));
        String name = alphaStates.computeIfAbsent(quantized, k -> "GS" + alphaStates.size());
        if (!name.equals(currentAlphaName)) {
            stream.append('/').append(name).append(" gs\n");
            currentAlphaName = name;
        }
    }

    public void setLineWidth(double lineWidth) {
        double w = Math.max(0.1, lineWidth);
        if (Math.abs(w - lastLineWidth) > 1e-4) {
            stream.append(fmt(w)).append(" w\n");
            lastLineWidth = w;
        }
    }

    public void setStrokeColor(Color c) {
        int rgb = c.getRGB() & 0x00FFFFFF;
        if (rgb != lastStrokeRgb) {
            stream.append(fmt(c.getRed() / 255.0)).append(' ')
                  .append(fmt(c.getGreen() / 255.0)).append(' ')
                  .append(fmt(c.getBlue() / 255.0)).append(" RG\n");
            lastStrokeRgb = rgb;
        }
    }

    public void setFillColor(Color c) {
        int rgb = c.getRGB() & 0x00FFFFFF;
        if (rgb != lastFillRgb) {
            stream.append(fmt(c.getRed() / 255.0)).append(' ')
                  .append(fmt(c.getGreen() / 255.0)).append(' ')
                  .append(fmt(c.getBlue() / 255.0)).append(" rg\n");
            lastFillRgb = rgb;
        }
    }

    public void drawLine(double x1, double y1, double x2, double y2) {
        stream.append(fmt(x1)).append(' ').append(fmt(toPdfY(y1))).append(" m ")
              .append(fmt(x2)).append(' ').append(fmt(toPdfY(y2))).append(" l S\n");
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
        double py = toPdfY(cy);
        double k = radius * KAPPA;
        setAlpha(fill.getAlpha() / 255.0);
        setFillColor(fill);
        setStrokeColor(stroke);
        setLineWidth(strokeWidth);

        stream.append(fmt(cx + radius)).append(' ').append(fmt(py)).append(" m\n")
              .append(fmt(cx + radius)).append(' ').append(fmt(py + k)).append(' ')
              .append(fmt(cx + k)).append(' ').append(fmt(py + radius)).append(' ')
              .append(fmt(cx)).append(' ').append(fmt(py + radius)).append(" c\n")
              .append(fmt(cx - k)).append(' ').append(fmt(py + radius)).append(' ')
              .append(fmt(cx - radius)).append(' ').append(fmt(py + k)).append(' ')
              .append(fmt(cx - radius)).append(' ').append(fmt(py)).append(" c\n")
              .append(fmt(cx - radius)).append(' ').append(fmt(py - k)).append(' ')
              .append(fmt(cx - k)).append(' ').append(fmt(py - radius)).append(' ')
              .append(fmt(cx)).append(' ').append(fmt(py - radius)).append(" c\n")
              .append(fmt(cx + k)).append(' ').append(fmt(py - radius)).append(' ')
              .append(fmt(cx + radius)).append(' ').append(fmt(py - k)).append(' ')
              .append(fmt(cx + radius)).append(' ').append(fmt(py)).append(" c B\n");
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
        setAlpha(fill.getAlpha() / 255.0);
        setFillColor(fill);
        setStrokeColor(stroke);
        setLineWidth(strokeWidth);

        stream.append(fmt(xs[0])).append(' ').append(fmt(toPdfY(ys[0]))).append(" m ");
        for (int i = 1; i < n; i++) {
            stream.append(fmt(xs[i])).append(' ').append(fmt(toPdfY(ys[i]))).append(" l ");
        }
        stream.append("h B\n");
    }

    public void writeTo(File file) throws IOException {
        byte[] rawContent = stream.toString().getBytes(StandardCharsets.US_ASCII);
        ByteArrayOutputStream compressed = new ByteArrayOutputStream();
        try (DeflaterOutputStream deflater = new DeflaterOutputStream(compressed)) {
            deflater.write(rawContent);
        }
        byte[] contentBytes = compressed.toByteArray();

        List<byte[]> objects = new ArrayList<>();
        // 1: Catalog
        objects.add("<< /Type /Catalog /Pages 2 0 R >>".getBytes(StandardCharsets.US_ASCII));
        // 2: Pages
        objects.add("<< /Type /Pages /Kids [3 0 R] /Count 1 >>".getBytes(StandardCharsets.US_ASCII));

        // 3: Page (references 4 0 R content, ExtGState starting at object 5)
        StringBuilder extDict = new StringBuilder();
        int gsObjId = 5;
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
                "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %s %s] /Resources << /ExtGState << %s>> >> /Contents 4 0 R >>",
                fmt(width), fmt(height), extDict.toString());
        objects.add(pageObj.getBytes(StandardCharsets.US_ASCII));

        // 4: Content stream
        ByteArrayOutputStream contentObj = new ByteArrayOutputStream();
        byte[] header = ("<< /Length " + contentBytes.length + " /Filter /FlateDecode >>\nstream\n")
                .getBytes(StandardCharsets.US_ASCII);
        contentObj.write(header);
        contentObj.write(contentBytes);
        contentObj.write("\nendstream".getBytes(StandardCharsets.US_ASCII));
        objects.add(contentObj.toByteArray());

        // 5+: ExtGState objects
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

    private static String fmt(double val) {
        return String.format(Locale.ROOT, "%.3f", val);
    }
}
