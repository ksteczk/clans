package clans.gui;

import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.GridLayout;
import java.awt.Insets;

import javax.swing.AbstractButton;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComponent;
import javax.swing.JMenuBar;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JTextArea;
import javax.swing.JTextField;
import javax.swing.UIManager;
import javax.swing.UnsupportedLookAndFeelException;
import javax.swing.border.Border;

/**
 * Shared modern Swing look-and-feel and styling helpers for CLANS windows.
 * Uses JDK's built-in Nimbus Look &amp; Feel with a cohesive slate/blue palette
 * so no external UI library dependency is required.
 */
public final class ModernUiTheme {

    public static final Color BG_WINDOW = new Color(244, 246, 249);
    public static final Color BG_PANEL = new Color(238, 242, 246);
    public static final Color BG_SURFACE = Color.WHITE;
    public static final Color BG_READONLY = new Color(241, 245, 249);
    public static final Color BORDER_SUBTLE = new Color(203, 213, 225);
    public static final Color TEXT_PRIMARY = new Color(30, 41, 59);
    public static final Color TEXT_MUTED = new Color(71, 85, 105);
    public static final Color ACCENT_BLUE = new Color(37, 99, 235);
    public static final Color ACCENT_BLUE_SOFT = new Color(219, 234, 254);
    public static final Color ACCENT_DARK = new Color(15, 23, 42);

    private static volatile boolean installed = false;

    private ModernUiTheme() {
    }

    /**
     * Installs Nimbus Look &amp; Feel and modern UI defaults once per JVM session.
     * Safe to invoke from headless environments (fails gracefully if toolkit unavailable).
     */
    public static synchronized void installOnce() {
        if (installed) {
            return;
        }
        installed = true;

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

        Font baseFont = new Font("SansSerif", Font.PLAIN, 13);
        UIManager.put("defaultFont", baseFont);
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
     * Styles the bottom 3x5 control bar while preserving the exact GridLayout(3, 5) cell positions.
     */
    public static void styleControlBar(JPanel panel, JMenuBar menuBar) {
        panel.setLayout(new GridLayout(3, 5, 6, 6));
        panel.setBackground(BG_PANEL);
        Border topDivider = BorderFactory.createMatteBorder(1, 0, 0, 0, BORDER_SUBTLE);
        Border innerPadding = BorderFactory.createEmptyBorder(8, 10, 8, 10);
        panel.setBorder(BorderFactory.createCompoundBorder(topDivider, innerPadding));

        if (menuBar != null) {
            menuBar.setBackground(BG_SURFACE);
            menuBar.setBorder(BorderFactory.createMatteBorder(0, 0, 1, 0, BORDER_SUBTLE));
        }
    }

    public static void styleToolbarButton(AbstractButton button, boolean primary) {
        button.setFocusPainted(false);
        button.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        button.setMargin(new Insets(5, 10, 5, 10));
        if (primary) {
            button.setBackground(ACCENT_BLUE);
            button.setForeground(Color.WHITE);
            button.setFont(button.getFont().deriveFont(Font.BOLD));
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
