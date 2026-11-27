package clans.gui;

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GridLayout;
import java.awt.Insets;

import javax.swing.AbstractButton;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComponent;
import javax.swing.JLabel;
import javax.swing.JMenuBar;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JTextArea;
import javax.swing.JTextField;
import javax.swing.SwingConstants;
import javax.swing.UIManager;
import javax.swing.UnsupportedLookAndFeelException;
import javax.swing.border.Border;

import mdlaf.MaterialLookAndFeel;
import mdlaf.components.button.MaterialButtonUI;
import mdlaf.themes.MaterialLiteTheme;
import mdlaf.utils.MaterialDrawingUtils;

/**
 * Shared modern Swing look-and-feel and styling helpers for CLANS windows.
 * Uses {@code material-ui-swing} ({@link MaterialLiteTheme}) with a safe fallback to
 * Nimbus / system Look &amp; Feel if Material initialization is unavailable.
 */
public final class ModernUiTheme {

    public enum RunButtonState {
        START,
        STOP,
        RESUME
    }

    public static final Color BG_WINDOW = new Color(250, 250, 250);
    public static final Color BG_PANEL = new Color(245, 247, 250);
    public static final Color BG_SURFACE = Color.WHITE;
    public static final Color BG_READONLY = new Color(241, 245, 249);
    public static final Color BORDER_SUBTLE = new Color(209, 217, 224);
    public static final Color TEXT_PRIMARY = new Color(33, 37, 41);
    public static final Color TEXT_MUTED = new Color(96, 112, 128);
    public static final Color ACCENT_BLUE = new Color(25, 118, 210);
    public static final Color ACCENT_BLUE_HOVER = new Color(21, 101, 192);
    public static final Color ACCENT_BLUE_PRESSED = new Color(13, 71, 161);
    public static final Color ACCENT_RED = new Color(211, 47, 47);
    public static final Color ACCENT_RED_HOVER = new Color(183, 28, 28);
    public static final Color ACCENT_RED_PRESSED = new Color(142, 0, 0);
    public static final Color ACCENT_GREEN = new Color(46, 125, 50);
    public static final Color ACCENT_GREEN_HOVER = new Color(27, 94, 32);
    public static final Color ACCENT_GREEN_PRESSED = new Color(0, 61, 0);
    public static final Color DISABLED_BG = new Color(226, 232, 240);
    public static final Color DISABLED_FG = new Color(100, 116, 139);
    public static final Color ACCENT_BLUE_SOFT = new Color(227, 242, 253);
    public static final Color ACCENT_DARK = new Color(38, 50, 56);

    private static volatile boolean installed = false;
    private static volatile boolean materialActive = false;

    private ModernUiTheme() {
    }

    /**
     * Installs {@code MaterialLookAndFeel} ({@code MaterialLiteTheme}) once per JVM session,
     * falling back gracefully to Nimbus / System L&amp;F if needed.
     */
    public static synchronized void installOnce() {
        if (installed) {
            return;
        }
        installed = true;

        boolean lafSet = false;
        try {
            UIManager.setLookAndFeel(new MaterialLookAndFeel(new MaterialLiteTheme()));
            materialActive = true;
            lafSet = true;
        } catch (Throwable materialError) {
            materialActive = false;
            System.err.println("Notice: Material UI Look & Feel unavailable ("
                    + materialError.getMessage() + "); falling back to Nimbus.");
        }

        if (!lafSet) {
            try {
                boolean nimbusSet = false;
                for (UIManager.LookAndFeelInfo info : UIManager.getInstalledLookAndFeels()) {
                    if ("Nimbus".equals(info.getName())) {
                        UIManager.setLookAndFeel(info.getClassName());
                        nimbusSet = true;
                        break;
                    }
                }
                if (!nimbusSet) {
                    UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
                }
            } catch (ClassNotFoundException | InstantiationException | IllegalAccessException
                    | UnsupportedLookAndFeelException ignored) {
                // Keep default L&F if Nimbus/System cannot be loaded
            }
        }

        Font baseFont = new Font("SansSerif", Font.PLAIN, 13);
        UIManager.put("defaultFont", baseFont);
        if (!materialActive) {
            UIManager.put("control", BG_WINDOW);
            UIManager.put("info", BG_SURFACE);
            UIManager.put("nimbusBase", new Color(71, 85, 105));
            UIManager.put("nimbusBlueGrey", new Color(226, 232, 240));
            UIManager.put("nimbusSelectionBackground", ACCENT_BLUE);
            UIManager.put("nimbusSelectedText", Color.WHITE);
            UIManager.put("nimbusFocus", ACCENT_BLUE);
            UIManager.put("text", TEXT_PRIMARY);
            UIManager.put("textForeground", TEXT_PRIMARY);
            UIManager.put("textBackground", BG_SURFACE);
        }

        UIManager.put("Button.font", baseFont);
        UIManager.put("ToggleButton.font", baseFont);
        UIManager.put("Label.font", baseFont);
        UIManager.put("CheckBox.font", baseFont);
        UIManager.put("TextField.font", baseFont);
        UIManager.put("TextArea.font", baseFont);
        UIManager.put("Menu.font", baseFont);
        UIManager.put("MenuItem.font", baseFont);
        UIManager.put("CheckBoxMenuItem.font", baseFont);
        UIManager.put("ToolTip.background", ACCENT_DARK);
        UIManager.put("ToolTip.foreground", Color.WHITE);
        UIManager.put("ToolTip.border", BorderFactory.createEmptyBorder(4, 8, 4, 8));
        UIManager.put("Button.defaultButtonFollowsFocus", Boolean.TRUE);
    }

    /**
     * Returns {@code true} if {@code material-ui-swing} was successfully installed as the active L&amp;F.
     */
    public static boolean isMaterialActive() {
        return materialActive;
    }

    /**
     * Styles the bottom 4x5 control bar while preserving GridLayout(4, 5) cell positions.
     */
    public static void styleControlBar(JPanel panel, JMenuBar menuBar) {
        panel.setLayout(new GridLayout(4, 5, 6, 6));
        panel.setBackground(BG_PANEL);
        Border topDivider = BorderFactory.createMatteBorder(1, 0, 0, 0, BORDER_SUBTLE);
        Border innerPadding = BorderFactory.createEmptyBorder(8, 10, 8, 10);
        panel.setBorder(BorderFactory.createCompoundBorder(topDivider, innerPadding));

        if (menuBar != null) {
            menuBar.setBackground(BG_SURFACE);
            menuBar.setBorder(BorderFactory.createMatteBorder(0, 0, 1, 0, BORDER_SUBTLE));
        }
    }

    /**
     * Styles a compact label + input cell inside the main bottom toolbar grid.
     */
    public static void styleCompactParamCell(JPanel cell, JLabel label, JTextField field) {
        cell.setOpaque(false);
        cell.setLayout(new BorderLayout(6, 0));
        label.setForeground(TEXT_PRIMARY);
        label.setFont(label.getFont().deriveFont(Font.PLAIN, 12f));
        label.setHorizontalAlignment(SwingConstants.RIGHT);
        styleTextField(field, false);
        field.setHorizontalAlignment(SwingConstants.RIGHT);
        cell.add(label, BorderLayout.WEST);
        cell.add(field, BorderLayout.CENTER);
    }

    public static void styleToolbarButton(AbstractButton button, boolean primary) {
        button.setFocusPainted(false);
        button.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        button.setMargin(new Insets(5, 10, 5, 10));
        if (primary) {
            button.setFont(button.getFont().deriveFont(Font.BOLD));
            applySolidColors(button, ACCENT_BLUE, ACCENT_BLUE_HOVER, ACCENT_BLUE_PRESSED, Color.WHITE);
        }
    }

    /**
     * Applies distinct semantic state colors to the Start/Stop/Resume run button
     * without letting Material's default hover timer revert the background to grey.
     */
    public static void styleRunStateButton(AbstractButton button, RunButtonState state) {
        button.setFocusPainted(false);
        button.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        button.setMargin(new Insets(5, 10, 5, 10));
        Font currentFont = button.getFont();
        if (currentFont != null && !currentFont.isBold()) {
            button.setFont(currentFont.deriveFont(Font.BOLD));
        }
        switch (state) {
            case STOP:
                applySolidColors(button, ACCENT_RED, ACCENT_RED_HOVER, ACCENT_RED_PRESSED, Color.WHITE);
                break;
            case RESUME:
                applySolidColors(button, ACCENT_GREEN, ACCENT_GREEN_HOVER, ACCENT_GREEN_PRESSED, Color.WHITE);
                break;
            case START:
            default:
                applySolidColors(button, ACCENT_BLUE, ACCENT_BLUE_HOVER, ACCENT_BLUE_PRESSED, Color.WHITE);
                break;
        }
    }

    private static void applySolidColors(
            AbstractButton button,
            Color baseBg,
            Color hoverBg,
            Color pressedBg,
            Color fgColor) {
        if (materialActive && button instanceof JButton) {
            if (button.getUI() instanceof SolidStateButtonUI) {
                SolidStateButtonUI solidUi = (SolidStateButtonUI) button.getUI();
                solidUi.setColors(baseBg, hoverBg, pressedBg, fgColor);
            } else {
                button.setUI(new SolidStateButtonUI(baseBg, hoverBg, pressedBg, fgColor));
            }
        }
        button.setBackground(baseBg);
        button.setForeground(fgColor);
        button.repaint();
    }

    /**
     * Custom {@link MaterialButtonUI} for semantic primary/action buttons.
     * Disables {@code MaterialUITimer} (which caches initial grey theme colors and overwrites
     * custom backgrounds on hover or enable toggles) and paints state colors deterministically.
     */
    private static final class SolidStateButtonUI extends MaterialButtonUI {
        private Color baseBg;
        private Color hoverBg;
        private Color pressedBg;
        private Color fgColor;

        SolidStateButtonUI(Color baseBg, Color hoverBg, Color pressedBg, Color fgColor) {
            setColors(baseBg, hoverBg, pressedBg, fgColor);
        }

        void setColors(Color baseBg, Color hoverBg, Color pressedBg, Color fgColor) {
            this.baseBg = baseBg;
            this.hoverBg = hoverBg;
            this.pressedBg = pressedBg;
            this.fgColor = fgColor;
            this.background = baseBg;
            this.defaultBackground = baseBg;
            this.foreground = fgColor;
            this.defaultForeground = fgColor;
            this.disabledBackground = DISABLED_BG;
            this.disabledForeground = DISABLED_FG;
        }

        @Override
        public void installUI(JComponent c) {
            this.mouseHoverEnabled = Boolean.FALSE;
            super.installUI(c);
            this.defaultButton = Boolean.FALSE;
            this.borderEnabled = Boolean.FALSE;
            this.background = baseBg;
            this.defaultBackground = baseBg;
            this.foreground = fgColor;
            this.defaultForeground = fgColor;
            this.disabledBackground = DISABLED_BG;
            this.disabledForeground = DISABLED_FG;
            if (c instanceof AbstractButton) {
                AbstractButton btn = (AbstractButton) c;
                btn.setRolloverEnabled(true);
                btn.setOpaque(false);
                btn.setContentAreaFilled(true);
            }
        }

        @Override
        protected void paintBackground(Graphics g, JComponent c) {
            Graphics2D g2 = (Graphics2D) MaterialDrawingUtils.getAliasedGraphics(g).create();
            try {
                Color fill;
                if (!c.isEnabled()) {
                    fill = DISABLED_BG;
                } else if (c instanceof AbstractButton) {
                    AbstractButton btn = (AbstractButton) c;
                    if (btn.getModel().isPressed()) {
                        fill = pressedBg;
                    } else if (btn.getModel().isRollover()) {
                        fill = hoverBg;
                    } else {
                        fill = baseBg;
                    }
                } else {
                    fill = baseBg;
                }
                g2.setColor(fill);
                int radius = Math.max(arch, 6);
                g2.fillRoundRect(0, 0, c.getWidth(), c.getHeight(), radius, radius);
            } finally {
                g2.dispose();
            }
        }

        @Override
        protected void paintButtonPressed(Graphics g, AbstractButton b) {
            // Press feedback color is painted cleanly in paintBackground
        }
    }

    public static void styleCheckBox(JCheckBox checkBox) {
        checkBox.setOpaque(false);
        checkBox.setForeground(TEXT_PRIMARY);
        checkBox.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        checkBox.setBorder(BorderFactory.createEmptyBorder(2, 4, 2, 4));
    }

    public static void styleTextField(JTextField field, boolean readOnly) {
        field.setForeground(readOnly ? TEXT_MUTED : TEXT_PRIMARY);
        field.setBackground(readOnly ? BG_READONLY : BG_SURFACE);
        field.setMargin(new Insets(4, 8, 4, 8));
        if (readOnly) {
            field.setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createLineBorder(BORDER_SUBTLE, 1),
                    BorderFactory.createEmptyBorder(3, 6, 3, 6)));
        }
    }

    public static void styleDialogHeader(JTextField headerField) {
        headerField.setEditable(false);
        headerField.setBackground(ACCENT_DARK);
        headerField.setForeground(Color.WHITE);
        headerField.setFont(headerField.getFont().deriveFont(Font.BOLD, 15f));
        headerField.setHorizontalAlignment(JTextField.CENTER);
        headerField.setBorder(BorderFactory.createEmptyBorder(10, 14, 10, 14));
    }

    public static void styleDialogTextArea(JTextArea area, JScrollPane scrollPane, int width, int height) {
        area.setEditable(false);
        area.setLineWrap(true);
        area.setWrapStyleWord(true);
        area.setBackground(BG_SURFACE);
        area.setForeground(TEXT_PRIMARY);
        area.setFont(new Font("SansSerif", Font.PLAIN, 13));
        area.setMargin(new Insets(12, 14, 12, 14));
        if (scrollPane != null) {
            scrollPane.setPreferredSize(new Dimension(width, height));
            scrollPane.setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createEmptyBorder(8, 10, 8, 10),
                    BorderFactory.createLineBorder(BORDER_SUBTLE, 1)));
            scrollPane.getViewport().setBackground(BG_SURFACE);
        }
    }

    public static void styleFooterPanel(JPanel footer, JButton closeButton) {
        footer.setBackground(BG_PANEL);
        footer.setBorder(BorderFactory.createCompoundBorder(
                BorderFactory.createMatteBorder(1, 0, 0, 0, BORDER_SUBTLE),
                BorderFactory.createEmptyBorder(8, 10, 8, 10)));
        if (closeButton != null) {
            styleToolbarButton(closeButton, true);
        }
    }

    public static void styleContentPanel(JComponent component) {
        component.setBackground(BG_WINDOW);
        component.setBorder(BorderFactory.createEmptyBorder(10, 12, 10, 12));
    }
}
