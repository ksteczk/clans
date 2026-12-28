package clans.gui;

import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.Insets;
import java.awt.RenderingHints;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;

import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JComponent;
import javax.swing.JLabel;
import javax.swing.JLayeredPane;
import javax.swing.JPanel;

import clans.algorithms.fruchtermanreingold.LayoutEngineType;

/**
 * Wraps the lightweight {@link DrawArea} canvas in a {@link JLayeredPane} and floats
 * top-right HUD pills ({@code Round: N} status badge, clickable layout-engine pill, and clickable
 * {@code CPU}/{@code GPU} pill) without blocking mouse interaction over the graph canvas.
 */
public class ViewportHudPanel extends JLayeredPane {

    private static final long serialVersionUID = 1L;

    private static final Color ROUND_PILL_BG = new Color(0x23, 0x25, 0x29, 235);
    private static final Color ROUND_PILL_BORDER = new Color(0x3F, 0x43, 0x4A);
    private static final Color STATUS_DOT_RUNNING = new Color(0x22, 0xC5, 0x5E);
    private static final Color STATUS_DOT_IDLE = new Color(0x9C, 0xA3, 0xAF);

    private final JComponent canvas;
    private final JPanel hudRow;
    private final RoundStatusPill roundPill;
    private final EngineModePill engineModePill;
    private final ComputeModePill computeModePill;

    public ViewportHudPanel(JComponent canvas, final Runnable onToggleComputeMode) {
        this(canvas, onToggleComputeMode, null);
    }

    public ViewportHudPanel(JComponent canvas, final Runnable onToggleComputeMode,
            final Runnable onClickLayoutEngine) {
        this.canvas = canvas;
        setLayout(null);

        this.roundPill = new RoundStatusPill();
        this.engineModePill = new EngineModePill();
        this.computeModePill = new ComputeModePill();
        if (onClickLayoutEngine != null) {
            this.engineModePill.addActionListener(new ActionListener() {
                @Override
                public void actionPerformed(ActionEvent e) {
                    onClickLayoutEngine.run();
                }
            });
        }
        if (onToggleComputeMode != null) {
            this.computeModePill.addActionListener(new ActionListener() {
                @Override
                public void actionPerformed(ActionEvent e) {
                    onToggleComputeMode.run();
                }
            });
        }

        this.hudRow = new JPanel(new FlowLayout(FlowLayout.RIGHT, 6, 0));
        this.hudRow.setOpaque(false);
        this.hudRow.add(this.roundPill);
        this.hudRow.add(this.engineModePill);
        this.hudRow.add(this.computeModePill);

        add(this.canvas, JLayeredPane.DEFAULT_LAYER);
        add(this.hudRow, JLayeredPane.PALETTE_LAYER);
    }

    @Override
    public void doLayout() {
        int w = getWidth();
        int h = getHeight();
        canvas.setBounds(0, 0, w, h);
        Dimension pref = hudRow.getPreferredSize();
        int pillW = pref.width;
        int pillH = pref.height;
        int margin = 12;
        hudRow.setBounds(Math.max(margin, w - pillW - margin), margin, pillW, pillH);
    }

    @Override
    public Dimension getPreferredSize() {
        return canvas.getPreferredSize();
    }

    @Override
    public Dimension getMinimumSize() {
        return canvas.getMinimumSize();
    }

    public void setRoundText(String text) {
        roundPill.setText(text);
        repositionHudRow();
    }

    public String getRoundText() {
        return roundPill.getText();
    }

    public void setComputing(boolean running) {
        roundPill.setRunning(running);
    }

    public void setGpuState(boolean gpuActive, String tooltip) {
        computeModePill.setGpuActive(gpuActive);
        computeModePill.setToolTipText(tooltip);
        repositionHudRow();
    }

    public boolean isGpuState() {
        return computeModePill.isGpuActive();
    }

    public void setLayoutEngine(LayoutEngineType engine) {
        engineModePill.setLayoutEngine(engine);
        repositionHudRow();
    }

    public LayoutEngineType getLayoutEngine() {
        return engineModePill.getLayoutEngine();
    }

    public JComponent getEnginePillComponent() {
        return engineModePill;
    }

    private void repositionHudRow() {
        Dimension pref = hudRow.getPreferredSize();
        int w = getWidth();
        int margin = 12;
        hudRow.setBounds(Math.max(margin, w - pref.width - margin), margin, pref.width, pref.height);
        hudRow.revalidate();
        hudRow.repaint();
    }

    private static final class RoundStatusPill extends JPanel {
        private static final long serialVersionUID = 1L;
        private final JLabel dotLabel;
        private final JLabel textLabel;
        private boolean running = false;

        RoundStatusPill() {
            setOpaque(false);
            setLayout(new FlowLayout(FlowLayout.LEFT, 6, 4));
            setBorder(BorderFactory.createEmptyBorder(0, 6, 0, 8));

            dotLabel = new JLabel() {
                private static final long serialVersionUID = 1L;

                @Override
                public Dimension getPreferredSize() {
                    return new Dimension(8, 8);
                }

                @Override
                protected void paintComponent(Graphics g) {
                    Graphics2D g2 = (Graphics2D) g.create();
                    try {
                        g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                        g2.setColor(running ? STATUS_DOT_RUNNING : STATUS_DOT_IDLE);
                        g2.fillOval(0, 0, 7, 7);
                    } finally {
                        g2.dispose();
                    }
                }
            };

            textLabel = new JLabel("Round: 0");
            textLabel.setForeground(Color.WHITE);
            textLabel.setFont(new Font(Font.MONOSPACED, Font.BOLD, 12));

            add(dotLabel);
            add(textLabel);
        }

        void setText(String text) {
            textLabel.setText(text);
        }

        String getText() {
            return textLabel.getText();
        }

        void setRunning(boolean running) {
            if (this.running != running) {
                this.running = running;
                dotLabel.repaint();
            }
        }

        @Override
        protected void paintComponent(Graphics g) {
            Graphics2D g2 = (Graphics2D) g.create();
            try {
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                int w = getWidth();
                int h = getHeight();
                g2.setColor(ROUND_PILL_BG);
                g2.fillRoundRect(0, 0, w - 1, h - 1, h, h);
                g2.setColor(ROUND_PILL_BORDER);
                g2.drawRoundRect(0, 0, w - 1, h - 1, h, h);
            } finally {
                g2.dispose();
            }
        }
    }

    private static final class EngineModePill extends JButton {
        private static final long serialVersionUID = 1L;
        private LayoutEngineType engine = LayoutEngineType.FRUCHTERMAN_REINGOLD;

        EngineModePill() {
            setFocusPainted(false);
            setBorderPainted(false);
            setContentAreaFilled(false);
            setOpaque(false);
            setRolloverEnabled(true);
            setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
            setForeground(Color.WHITE);
            setFont(new Font("SansSerif", Font.BOLD, 12));
            setMargin(new Insets(4, 10, 4, 11));
            setIconTextGap(5);
            setLayoutEngine(LayoutEngineType.FRUCHTERMAN_REINGOLD);
        }

        void setLayoutEngine(LayoutEngineType engine) {
            this.engine = (engine != null) ? engine : LayoutEngineType.FRUCHTERMAN_REINGOLD;
            setText(this.engine.getShortLabel());
            setIcon(StudioIcons.of(StudioIcons.Kind.SLIDERS, 13, Color.WHITE));
            setToolTipText(this.engine.getDisplayName() + " — " + this.engine.getDescription()
                    + " (click to switch)");
            repaint();
        }

        LayoutEngineType getLayoutEngine() {
            return engine;
        }

        private Color resolveBackground(boolean hover) {
            switch (engine) {
                case FORCE_ATLAS_2:
                    return hover ? new Color(0x14, 0xB8, 0xA6) : new Color(0x0D, 0x94, 0x88);
                case GRAPH_UMAP:
                    return hover ? new Color(0x8B, 0x5C, 0xF6) : new Color(0x7C, 0x3A, 0xED);
                case GRAPH_TSNE:
                    return hover ? new Color(0xDB, 0x27, 0x77) : new Color(0xBE, 0x18, 0x5D);
                case GRAPH_ANCHORMAP:
                    return hover ? new Color(0x0E, 0xA5, 0xE9) : new Color(0x02, 0x84, 0xC7);
                case FRUCHTERMAN_REINGOLD:
                default:
                    return hover ? new Color(0x4B, 0x55, 0x63) : new Color(0x37, 0x41, 0x51);
            }
        }

        @Override
        protected void paintComponent(Graphics g) {
            Graphics2D g2 = (Graphics2D) g.create();
            try {
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                int w = getWidth();
                int h = getHeight();
                g2.setColor(resolveBackground(getModel().isRollover()));
                g2.fillRoundRect(0, 0, w - 1, h - 1, h, h);
            } finally {
                g2.dispose();
            }
            super.paintComponent(g);
        }
    }

    private static final class ComputeModePill extends JButton {
        private static final long serialVersionUID = 1L;
        private boolean gpuActive = false;

        ComputeModePill() {
            setFocusPainted(false);
            setBorderPainted(false);
            setContentAreaFilled(false);
            setOpaque(false);
            setRolloverEnabled(true);
            setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
            setForeground(Color.WHITE);
            setFont(new Font("SansSerif", Font.BOLD, 12));
            setMargin(new Insets(4, 10, 4, 11));
            setIconTextGap(5);
            setGpuActive(false);
        }

        void setGpuActive(boolean gpuActive) {
            this.gpuActive = gpuActive;
            if (gpuActive) {
                setText("GPU");
                setIcon(StudioIcons.of(StudioIcons.Kind.ZAP, 13, Color.WHITE));
            } else {
                setText("CPU");
                setIcon(StudioIcons.of(StudioIcons.Kind.CPU, 13, Color.WHITE));
            }
            repaint();
        }

        boolean isGpuActive() {
            return gpuActive;
        }

        @Override
        protected void paintComponent(Graphics g) {
            Graphics2D g2 = (Graphics2D) g.create();
            try {
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                Color bg;
                if (gpuActive) {
                    bg = getModel().isRollover() ? ModernUiTheme.GPU_PILL_ORANGE_HOVER : ModernUiTheme.GPU_PILL_ORANGE;
                } else {
                    bg = getModel().isRollover() ? ModernUiTheme.CPU_PILL_BLUE_HOVER : ModernUiTheme.CPU_PILL_BLUE;
                }
                int w = getWidth();
                int h = getHeight();
                g2.setColor(bg);
                g2.fillRoundRect(0, 0, w - 1, h - 1, h, h);
            } finally {
                g2.dispose();
            }
            super.paintComponent(g);
        }
    }
}
