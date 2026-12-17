package clans.gui;

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.Insets;
import java.awt.RenderingHints;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;

import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JColorChooser;
import javax.swing.JComboBox;
import javax.swing.JDialog;
import javax.swing.JFileChooser;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JSlider;
import javax.swing.JSpinner;
import javax.swing.SpinnerNumberModel;
import javax.swing.Timer;
import javax.swing.event.ChangeEvent;
import javax.swing.event.ChangeListener;
import javax.swing.filechooser.FileNameExtensionFilter;

/**
 * Interactive image export dialog (PNG and vector PDF) with live antialiased preview,
 * aspect-ratio-locked resolution controls, symbol sizing, and connection blackness slider.
 */
public class DialogGenerateImage extends JDialog {

    private static final long serialVersionUID = 1L;

    private final ProgramWindow parent;
    private final double viewportAspect;
    private final int viewportWidth;
    private final int viewportHeight;

    private JComboBox<String> formatCombo;
    private JSpinner widthSpinner;
    private JSpinner heightSpinner;
    private JCheckBox lockAspectCheckbox;
    private JSpinner symbolSizeSpinner;
    private JSpinner outlineWidthSpinner;
    private JButton outlineColorButton;
    private Color outlineColor = ClusterImageRenderer.DEFAULT_OUTLINE_COLOR;
    private JSlider blacknessSlider;
    private JLabel blacknessValueLabel;
    private JCheckBox showConnectionsCheckbox;
    private JCheckBox showGroupsCheckbox;
    private JCheckBox exportGroupLegendCheckbox;
    private JCheckBox showLegendCheckbox;
    private JLabel outputSizeLabel;
    private PreviewPanel previewPanel;
    private Timer previewRefreshTimer;
    private boolean updatingDimensions = false;

    public DialogGenerateImage(ProgramWindow parent) {
        super(parent, "Generate Image", true);
        this.parent = parent;

        int vw = (parent.draw_area != null && parent.draw_area.getWidth() > 0) ? parent.draw_area.getWidth() : 800;
        if (parent.stereocheckboxmenuitem != null && parent.stereocheckboxmenuitem.isSelected()) {
            vw = Math.max(1, vw / 2);
        }
        int vh = (parent.draw_area != null && parent.draw_area.getHeight() > 0) ? parent.draw_area.getHeight() : 600;
        this.viewportWidth = vw;
        this.viewportHeight = vh;
        this.viewportAspect = (double) vw / (double) vh;

        synchronized (parent.dataLock) {
            ClusterImageRenderer.ensureDrawOrderAndPositions(parent.data, parent.draw_area);
        }

        initComponents();
        updateOutputSizeLabel();
        refreshPreviewNow();
        pack();
        setMinimumSize(new Dimension(880, 600));
        setLocationRelativeTo(parent);
    }

    private void initComponents() {
        setLayout(new BorderLayout(10, 10));

        previewPanel = new PreviewPanel();
        previewPanel.setPreferredSize(new Dimension(540, 520));
        previewPanel.setBorder(BorderFactory.createTitledBorder("Live Preview (Fast, No AA)"));
        add(previewPanel, BorderLayout.CENTER);

        JPanel controlsWrapper = new JPanel(new BorderLayout(8, 8));
        controlsWrapper.setBorder(BorderFactory.createCompoundBorder(
                BorderFactory.createMatteBorder(0, 1, 0, 0, ModernUiTheme.getBorderColor()),
                BorderFactory.createEmptyBorder(10, 10, 10, 12)));
        controlsWrapper.setPreferredSize(new Dimension(350, 560));

        JPanel form = new JPanel(new GridBagLayout());
        GridBagConstraints gbc = new GridBagConstraints();
        gbc.insets = new Insets(3, 4, 3, 4);
        gbc.anchor = GridBagConstraints.WEST;
        gbc.fill = GridBagConstraints.HORIZONTAL;
        int row = 0;

        // Format
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Format:"), gbc);
        formatCombo = new JComboBox<>(new String[] { "PNG", "PDF" });
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(formatCombo, gbc);
        row++;

        // Default resolution: 1920 wide preserving viewport aspect ratio
        int defaultW = 1920;
        int defaultH = Math.max(100, (int) Math.round(defaultW / viewportAspect));

        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Width (px/pt):"), gbc);
        widthSpinner = new JSpinner(new SpinnerNumberModel(defaultW, 100, 16000, 10));
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(widthSpinner, gbc);
        row++;

        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Height (px/pt):"), gbc);
        heightSpinner = new JSpinner(new SpinnerNumberModel(defaultH, 100, 16000, 10));
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(heightSpinner, gbc);
        row++;

        lockAspectCheckbox = new JCheckBox("Lock viewport proportions", true);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(lockAspectCheckbox, gbc);
        gbc.gridwidth = 1;
        row++;

        // Quick resolution presets
        JPanel presetPanel = new JPanel(new FlowLayout(FlowLayout.LEFT, 4, 0));
        presetPanel.add(createPresetButton("View", viewportWidth));
        presetPanel.add(createPresetButton("1920", 1920));
        presetPanel.add(createPresetButton("2560", 2560));
        presetPanel.add(createPresetButton("4K", 3840));
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(presetPanel, gbc);
        gbc.gridwidth = 1;
        row++;

        // Symbol size
        final double autoSize = ClusterImageRenderer.computeAutoSymbolSize(parent.data.elements);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Symbol size:"), gbc);
        JPanel symbolRow = new JPanel(new BorderLayout(6, 0));
        symbolSizeSpinner = new JSpinner(new SpinnerNumberModel(autoSize, 1.0, 40.0, 0.5));
        JButton autoSymbolBtn = new JButton("Auto");
        autoSymbolBtn.setMargin(new Insets(2, 8, 2, 8));
        autoSymbolBtn.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                symbolSizeSpinner.setValue(autoSize);
            }
        });
        symbolRow.add(symbolSizeSpinner, BorderLayout.CENTER);
        symbolRow.add(autoSymbolBtn, BorderLayout.EAST);
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(symbolRow, gbc);
        row++;

        // Symbol outline thickness
        final double autoOutline = ClusterImageRenderer.computeAutoOutlineWidth(autoSize);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Outline width:"), gbc);
        JPanel outlineRow = new JPanel(new BorderLayout(6, 0));
        outlineWidthSpinner = new JSpinner(new SpinnerNumberModel(autoOutline, 0.0, 6.0, 0.25));
        JButton autoOutlineBtn = new JButton("Auto");
        autoOutlineBtn.setMargin(new Insets(2, 8, 2, 8));
        autoOutlineBtn.addActionListener(e -> {
            double currSym = ((Number) symbolSizeSpinner.getValue()).doubleValue();
            outlineWidthSpinner.setValue(ClusterImageRenderer.computeAutoOutlineWidth(currSym));
        });
        outlineRow.add(outlineWidthSpinner, BorderLayout.CENTER);
        outlineRow.add(autoOutlineBtn, BorderLayout.EAST);
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(outlineRow, gbc);
        row++;

        // Symbol outline color
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.weightx = 0;
        form.add(new JLabel("Outline color:"), gbc);
        outlineColorButton = new JButton();
        updateOutlineColorButton();
        outlineColorButton.addActionListener(e -> {
            Color chosen = JColorChooser.showDialog(DialogGenerateImage.this, "Choose Symbol Outline Color", outlineColor);
            if (chosen != null) {
                outlineColor = chosen;
                updateOutlineColorButton();
                schedulePreviewRefresh();
            }
        });
        gbc.gridx = 1;
        gbc.weightx = 1;
        form.add(outlineColorButton, gbc);
        row++;

        // Connection blackness intensity slider
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        JPanel sliderHeader = new JPanel(new BorderLayout());
        sliderHeader.add(new JLabel("Connection blackness:"), BorderLayout.WEST);
        blacknessValueLabel = new JLabel("100%");
        sliderHeader.add(blacknessValueLabel, BorderLayout.EAST);
        form.add(sliderHeader, gbc);
        row++;

        blacknessSlider = new JSlider(10, 200, 100);
        blacknessSlider.setMajorTickSpacing(50);
        blacknessSlider.setPaintTicks(true);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(blacknessSlider, gbc);
        gbc.gridwidth = 1;
        row++;

        // Visibility toggles
        boolean defaultConn = parent.showConnectionsCheckbox != null && parent.showConnectionsCheckbox.isSelected();
        boolean hasVisibleGroups = !ClusterImageRenderer.collectVisibleGroups(parent.data).isEmpty();
        showConnectionsCheckbox = new JCheckBox("Draw connections", defaultConn);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(showConnectionsCheckbox, gbc);
        row++;

        showGroupsCheckbox = new JCheckBox("Draw visible groups", hasVisibleGroups);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(showGroupsCheckbox, gbc);
        row++;

        exportGroupLegendCheckbox = new JCheckBox("Export group legend (separate file)", hasVisibleGroups);
        exportGroupLegendCheckbox.setEnabled(showGroupsCheckbox.isSelected() && hasVisibleGroups);
        exportGroupLegendCheckbox.setToolTipText("Saves a separate legend_<filename> file with round group symbols in Arial font");
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(exportGroupLegendCheckbox, gbc);
        row++;

        showLegendCheckbox = new JCheckBox("Draw connection legend", defaultConn);
        showLegendCheckbox.setEnabled(defaultConn);
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(showLegendCheckbox, gbc);
        row++;

        outputSizeLabel = new JLabel(" ");
        outputSizeLabel.setForeground(ModernUiTheme.getTextMuted());
        outputSizeLabel.setFont(outputSizeLabel.getFont().deriveFont(Math.max(10f, outputSizeLabel.getFont().getSize2D() - 1f)));
        gbc.gridx = 0;
        gbc.gridy = row;
        gbc.gridwidth = 2;
        form.add(outputSizeLabel, gbc);
        row++;

        JPanel formHolder = new JPanel(new BorderLayout());
        formHolder.add(form, BorderLayout.NORTH);
        javax.swing.JScrollPane formScroll = new javax.swing.JScrollPane(
                formHolder,
                javax.swing.JScrollPane.VERTICAL_SCROLLBAR_AS_NEEDED,
                javax.swing.JScrollPane.HORIZONTAL_SCROLLBAR_NEVER);
        formScroll.setBorder(BorderFactory.createEmptyBorder());
        controlsWrapper.add(formScroll, BorderLayout.CENTER);

        // Action buttons
        JPanel buttons = new JPanel(new FlowLayout(FlowLayout.RIGHT, 8, 6));
        JButton cancelButton = new JButton("Cancel");
        cancelButton.addActionListener(e -> dispose());
        JButton exportButton = new JButton("Generate & Save...");
        ModernUiTheme.styleToolbarButton(exportButton, true);
        exportButton.addActionListener(e -> performExport());
        buttons.add(cancelButton);
        buttons.add(exportButton);
        controlsWrapper.add(buttons, BorderLayout.SOUTH);

        add(controlsWrapper, BorderLayout.EAST);

        // Listeners
        formatCombo.addActionListener(e -> updateOutputSizeLabel());
        widthSpinner.addChangeListener(new ChangeListener() {
            @Override
            public void stateChanged(ChangeEvent e) {
                if (updatingDimensions) {
                    return;
                }
                if (lockAspectCheckbox.isSelected()) {
                    updatingDimensions = true;
                    try {
                        int w = ((Number) widthSpinner.getValue()).intValue();
                        int h = Math.max(100, Math.min(16000, (int) Math.round(w / viewportAspect)));
                        heightSpinner.setValue(h);
                    } finally {
                        updatingDimensions = false;
                    }
                }
                updateOutputSizeLabel();
                schedulePreviewRefresh();
            }
        });

        heightSpinner.addChangeListener(new ChangeListener() {
            @Override
            public void stateChanged(ChangeEvent e) {
                if (updatingDimensions) {
                    return;
                }
                if (lockAspectCheckbox.isSelected()) {
                    updatingDimensions = true;
                    try {
                        int h = ((Number) heightSpinner.getValue()).intValue();
                        int w = Math.max(100, Math.min(16000, (int) Math.round(h * viewportAspect)));
                        widthSpinner.setValue(w);
                    } finally {
                        updatingDimensions = false;
                    }
                }
                updateOutputSizeLabel();
                schedulePreviewRefresh();
            }
        });

        lockAspectCheckbox.addActionListener(e -> {
            if (lockAspectCheckbox.isSelected()) {
                updatingDimensions = true;
                try {
                    int w = ((Number) widthSpinner.getValue()).intValue();
                    int h = Math.max(100, Math.min(16000, (int) Math.round(w / viewportAspect)));
                    heightSpinner.setValue(h);
                } finally {
                    updatingDimensions = false;
                }
                updateOutputSizeLabel();
                schedulePreviewRefresh();
            }
        });

        symbolSizeSpinner.addChangeListener(e -> schedulePreviewRefresh());
        outlineWidthSpinner.addChangeListener(e -> schedulePreviewRefresh());
        blacknessSlider.addChangeListener(e -> {
            blacknessValueLabel.setText(blacknessSlider.getValue() + "%");
            schedulePreviewRefresh();
        });
        showConnectionsCheckbox.addActionListener(e -> {
            showLegendCheckbox.setEnabled(showConnectionsCheckbox.isSelected());
            updateOutputSizeLabel();
            schedulePreviewRefresh();
        });
        showGroupsCheckbox.addActionListener(e -> {
            boolean groupsAvailable = !ClusterImageRenderer.collectVisibleGroups(parent.data).isEmpty();
            exportGroupLegendCheckbox.setEnabled(showGroupsCheckbox.isSelected() && groupsAvailable);
            schedulePreviewRefresh();
        });
        showLegendCheckbox.addActionListener(e -> {
            updateOutputSizeLabel();
            schedulePreviewRefresh();
        });
    }

    private void updateOutlineColorButton() {
        if (outlineColorButton == null) {
            return;
        }
        String hex = String.format("#%02X%02X%02X", outlineColor.getRed(), outlineColor.getGreen(), outlineColor.getBlue());
        outlineColorButton.setText(hex);
        final Color swatchColor = outlineColor;
        outlineColorButton.setIcon(new javax.swing.Icon() {
            @Override
            public void paintIcon(java.awt.Component c, Graphics g, int x, int y) {
                g.setColor(swatchColor);
                g.fillRect(x, y, getIconWidth(), getIconHeight());
                g.setColor(new Color(80, 85, 95));
                g.drawRect(x, y, getIconWidth() - 1, getIconHeight() - 1);
            }

            @Override
            public int getIconWidth() {
                return 16;
            }

            @Override
            public int getIconHeight() {
                return 12;
            }
        });
        outlineColorButton.setIconTextGap(8);
    }

    private void updateOutputSizeLabel() {
        if (outputSizeLabel == null) {
            return;
        }
        int targetW = ((Number) widthSpinner.getValue()).intValue();
        int targetH = ((Number) heightSpinner.getValue()).intValue();
        boolean drawLegend = showConnectionsCheckbox.isSelected() && showLegendCheckbox.isSelected();
        int legendH = ClusterImageRenderer.computeLegendBandHeight(targetW, targetH, drawLegend);
        boolean isPdf = "PDF".equalsIgnoreCase(String.valueOf(formatCombo.getSelectedItem()));
        String unit = isPdf ? "pt" : "px";
        if (legendH > 0) {
            outputSizeLabel.setText(String.format(
                    "Output: %d x %d %s (+%d %s)", targetW, targetH + legendH, unit, legendH, unit));
        } else {
            outputSizeLabel.setText(String.format("Output: %d x %d %s", targetW, targetH, unit));
        }
    }

    private JButton createPresetButton(String label, final int targetWidth) {
        JButton btn = new JButton(label);
        btn.setMargin(new Insets(2, 7, 2, 7));
        btn.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                updatingDimensions = true;
                try {
                    widthSpinner.setValue(Math.max(100, targetWidth));
                    int h = Math.max(100, (int) Math.round(targetWidth / viewportAspect));
                    heightSpinner.setValue(h);
                } finally {
                    updatingDimensions = false;
                }
                updateOutputSizeLabel();
                schedulePreviewRefresh();
            }
        });
        return btn;
    }

    private void schedulePreviewRefresh() {
        if (previewRefreshTimer == null) {
            previewRefreshTimer = new Timer(45, new ActionListener() {
                @Override
                public void actionPerformed(ActionEvent e) {
                    refreshPreviewNow();
                }
            });
            previewRefreshTimer.setRepeats(false);
        }
        previewRefreshTimer.restart();
    }

    private void refreshPreviewNow() {
        int targetW = ((Number) widthSpinner.getValue()).intValue();
        int targetH = ((Number) heightSpinner.getValue()).intValue();
        double aspect = (double) targetW / (double) Math.max(1, targetH);

        boolean drawConn = showConnectionsCheckbox.isSelected();
        boolean drawGroups = showGroupsCheckbox.isSelected();
        boolean drawLegend = showLegendCheckbox.isSelected();

        int maxPreviewW = Math.max(360, previewPanel.getWidth() > 40 ? previewPanel.getWidth() - 20 : 500);
        int rawMaxPreviewH = Math.max(260, previewPanel.getHeight() > 40 ? previewPanel.getHeight() - 30 : 440);
        int maxPreviewH = (drawConn && drawLegend) ? (int) Math.round(rawMaxPreviewH * 0.84) : rawMaxPreviewH;
        int pw;
        int ph;
        if ((double) maxPreviewW / maxPreviewH > aspect) {
            ph = maxPreviewH;
            pw = Math.max(100, (int) Math.round(ph * aspect));
        } else {
            pw = maxPreviewW;
            ph = Math.max(100, (int) Math.round(pw / aspect));
        }

        double symbolSize = ((Number) symbolSizeSpinner.getValue()).doubleValue();
        double outlineWidth = ((Number) outlineWidthSpinner.getValue()).doubleValue();
        double blacknessBalance = blacknessSlider.getValue() / 100.0;
        Color bg = parent.draw_area.innerAreaBackgroundColor;

        BufferedImage preview;
        synchronized (parent.dataLock) {
            ClusterImageRenderer.ensureDrawOrderAndPositions(parent.data, parent.draw_area);
            preview = ClusterImageRenderer.renderPreviewImage(
                    parent.data,
                    parent.draw_area,
                    pw,
                    ph,
                    symbolSize,
                    outlineWidth,
                    outlineColor,
                    blacknessBalance,
                    drawConn,
                    drawGroups,
                    drawLegend,
                    bg);
        }
        previewPanel.setPreviewImage(preview);
    }

    private void performExport() {
        String format = String.valueOf(formatCombo.getSelectedItem());
        boolean isPdf = "PDF".equalsIgnoreCase(format);
        String ext = isPdf ? "pdf" : "png";

        JFileChooser chooser = parent.fc;
        FileNameExtensionFilter filter = new FileNameExtensionFilter(
                isPdf ? "PDF Vector Image (*.pdf)" : "PNG Image (*.png)", ext);
        chooser.setFileFilter(filter);

        String baseName = (parent.data != null && parent.data.getBaseInputfileName() != null)
                ? parent.data.getBaseInputfileName()
                : "clans_plot";
        chooser.setSelectedFile(new File(baseName + "." + ext));

        if (chooser.showSaveDialog(this) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        File outFile = chooser.getSelectedFile();
        if (!outFile.getName().toLowerCase().endsWith("." + ext)) {
            outFile = new File(outFile.getParentFile(), outFile.getName() + "." + ext);
        }

        int targetW = ((Number) widthSpinner.getValue()).intValue();
        int targetH = ((Number) heightSpinner.getValue()).intValue();
        double symbolSize = ((Number) symbolSizeSpinner.getValue()).doubleValue();
        double outlineWidth = ((Number) outlineWidthSpinner.getValue()).doubleValue();
        double blacknessBalance = blacknessSlider.getValue() / 100.0;
        boolean drawConn = showConnectionsCheckbox.isSelected();
        boolean drawGroups = showGroupsCheckbox.isSelected();
        boolean exportGroupLegend = drawGroups && exportGroupLegendCheckbox.isSelected();
        boolean drawLegend = showLegendCheckbox.isSelected();
        Color bg = parent.draw_area.innerAreaBackgroundColor;
        Color dotColor = parent.draw_area.mainColor;

        File legendFile = null;
        boolean legendExported = false;
        setCursor(Cursor.getPredefinedCursor(Cursor.WAIT_CURSOR));
        try {
            synchronized (parent.dataLock) {
                ClusterImageRenderer.ensureDrawOrderAndPositions(parent.data, parent.draw_area);
                if (isPdf) {
                    ClusterImageRenderer.exportToPdf(
                            outFile, parent.data, parent.draw_area, targetW, targetH,
                            symbolSize, outlineWidth, outlineColor,
                            blacknessBalance, drawConn, drawGroups, drawLegend, bg, dotColor);
                    if (exportGroupLegend) {
                        legendFile = ClusterImageRenderer.buildGroupLegendFile(outFile);
                        legendExported = ClusterImageRenderer.exportGroupLegendToPdf(
                                legendFile, parent.data, parent.draw_area, targetW, targetH,
                                symbolSize, outlineWidth, outlineColor, bg);
                    }
                } else {
                    ClusterImageRenderer.exportToPng(
                            outFile, parent.data, parent.draw_area, targetW, targetH,
                            symbolSize, outlineWidth, outlineColor,
                            blacknessBalance, drawConn, drawGroups, drawLegend, bg, dotColor);
                    if (exportGroupLegend) {
                        legendFile = ClusterImageRenderer.buildGroupLegendFile(outFile);
                        legendExported = ClusterImageRenderer.exportGroupLegendToPng(
                                legendFile, parent.data, parent.draw_area, targetW, targetH,
                                symbolSize, outlineWidth, outlineColor, bg);
                    }
                }
            }
            StringBuilder msg = new StringBuilder("Image exported successfully:\n")
                    .append(outFile.getAbsolutePath());
            if (legendExported && legendFile != null) {
                msg.append("\n\nGroup legend exported:\n").append(legendFile.getAbsolutePath());
            }
            JOptionPane.showMessageDialog(
                    this,
                    msg.toString(),
                    "Generate Image",
                    JOptionPane.INFORMATION_MESSAGE);
            dispose();
        } catch (IOException ex) {
            JOptionPane.showMessageDialog(
                    this,
                    "Failed to export image:\n" + ex.getMessage(),
                    "Export Error",
                    JOptionPane.ERROR_MESSAGE);
        } finally {
            setCursor(Cursor.getDefaultCursor());
        }
    }

    private static final class PreviewPanel extends JPanel {
        private static final long serialVersionUID = 1L;
        private BufferedImage previewImage;

        PreviewPanel() {
            setBackground(new Color(235, 237, 240));
        }

        void setPreviewImage(BufferedImage img) {
            this.previewImage = img;
            repaint();
        }

        @Override
        protected void paintComponent(Graphics g) {
            super.paintComponent(g);
            if (previewImage == null) {
                return;
            }
            Graphics2D g2 = (Graphics2D) g;
            g2.setRenderingHint(RenderingHints.KEY_INTERPOLATION, RenderingHints.VALUE_INTERPOLATION_BILINEAR);
            int availW = getWidth() - 16;
            int availH = getHeight() - 26;
            int iw = previewImage.getWidth();
            int ih = previewImage.getHeight();
            double scale = Math.min(1.0, Math.min((double) availW / iw, (double) availH / ih));
            int drawW = (int) Math.round(iw * scale);
            int drawH = (int) Math.round(ih * scale);
            int x = (getWidth() - drawW) / 2;
            int y = 18 + (getHeight() - 18 - drawH) / 2;
            g2.drawImage(previewImage, x, y, drawW, drawH, null);
            g2.setColor(new Color(140, 145, 155));
            g2.drawRect(x, y, drawW, drawH);
        }
    }
}
