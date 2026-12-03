package clans.gui;

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.GridLayout;
import java.awt.Insets;
import java.util.List;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.prefs.Preferences;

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
import javax.swing.SwingUtilities;
import javax.swing.UIManager;
import javax.swing.plaf.ColorUIResource;

import com.formdev.flatlaf.FlatClientProperties;
import com.formdev.flatlaf.FlatLaf;
import com.formdev.flatlaf.themes.FlatMacDarkLaf;
import com.formdev.flatlaf.themes.FlatMacLightLaf;

import clans.Main;

/**
 * Shared FlatLaf "Scientific Studio" look-and-feel, Light/Dark palette, and styling helpers.
 * Defaults to Light ({@link FlatMacLightLaf}) and supports live switching to Dark ({@link FlatMacDarkLaf}).
 */
public final class ModernUiTheme {

    public enum RunButtonState {
        START,
        STOP,
        RESUME
    }

    private static final String PREF_DARK_THEME = "darkTheme";

    // Brand and semantic colors shared across Light and Dark modes
    public static final Color ACCENT_BLUE = new Color(0x1F, 0x7A, 0xE0);
    public static final Color ACCENT_BLUE_HOVER = new Color(0x2B, 0x85, 0xEB);
    public static final Color ACCENT_BLUE_PRESSED = new Color(0x16, 0x5D, 0xB3);
    public static final Color ACCENT_RED = new Color(0xDC, 0x26, 0x26);
    public static final Color ACCENT_RED_HOVER = new Color(0xEF, 0x44, 0x44);
    public static final Color ACCENT_RED_PRESSED = new Color(0xB9, 0x1C, 0x1C);
    public static final Color ACCENT_GREEN = new Color(0x16, 0xA3, 0x4A);
    public static final Color ACCENT_GREEN_HOVER = new Color(0x22, 0xC5, 0x5E);
    public static final Color ACCENT_GREEN_PRESSED = new Color(0x15, 0x80, 0x3D);

    public static final Color CPU_PILL_BLUE = new Color(0x25, 0x63, 0xEB);
    public static final Color CPU_PILL_BLUE_HOVER = new Color(0x1D, 0x4E, 0xD8);
    public static final Color GPU_PILL_ORANGE = new Color(0xEA, 0x58, 0x0C);
    public static final Color GPU_PILL_ORANGE_HOVER = new Color(0xC2, 0x41, 0x0C);

    public static final Color DISABLED_BG = new Color(209, 213, 219);
    public static final Color DISABLED_FG = new Color(107, 114, 128);
    public static final Color DISABLED_BG_DARK = new Color(0x34, 0x37, 0x3D);
    public static final Color DISABLED_FG_DARK = new Color(0x6B, 0x72, 0x80);

    // Light palette tokens
    public static final Color LIGHT_WINDOW_BG = new Color(0xF3, 0xF4, 0xF6);
    public static final Color LIGHT_INSPECTOR_BG = new Color(0xF8, 0xF9, 0xFA);
    public static final Color LIGHT_SURFACE_BG = Color.WHITE;
    public static final Color LIGHT_BORDER = new Color(0xD8, 0xDC, 0xE2);
    public static final Color LIGHT_TEXT_PRIMARY = new Color(0x11, 0x18, 0x27);
    public static final Color LIGHT_TEXT_MUTED = new Color(0x6B, 0x72, 0x80);
    public static final Color LIGHT_SELECTION_BG = new Color(0xDB, 0xEA, 0xFE);

    // Dark "Scientific Studio" palette tokens (matching #1E1F22 / #232529 / #34373D)
    public static final Color DARK_WINDOW_BG = new Color(0x1E, 0x1F, 0x22);
    public static final Color DARK_INPUT_BG = new Color(0x1E, 0x1F, 0x22);
    public static final Color DARK_INSPECTOR_BG = new Color(0x23, 0x25, 0x29);
    public static final Color DARK_SURFACE_BG = new Color(0x2B, 0x2E, 0x34);
    public static final Color DARK_BORDER = new Color(0x34, 0x37, 0x3D);
    public static final Color DARK_TEXT_PRIMARY = new Color(0xE5, 0xE7, 0xEB);
    public static final Color DARK_TEXT_MUTED = new Color(0x9C, 0xA3, 0xAF);
    public static final Color DARK_SELECTION_BG = new Color(0x1E, 0x3A, 0x5F);

    public static final Color ACCENT_DARK = new Color(0x1E, 0x29, 0x3B);

    private static final List<Runnable> THEME_LISTENERS = new CopyOnWriteArrayList<Runnable>();

    private static volatile boolean installed = false;
    private static volatile boolean flatLafActive = false;
    private static volatile boolean darkMode = false;

    private ModernUiTheme() {
    }

    /**
     * Installs FlatLaf once per JVM session (defaulting to Light, or the user's saved preference).
     */
    public static synchronized void installOnce() {
        if (installed) {
            return;
        }
        installed = true;
        boolean savedDark = readSavedDarkPreference();
        applyLaf(savedDark);
    }

    /**
     * Returns {@code true} if FlatLaf is installed as the active Look &amp; Feel.
     */
    public static boolean isFlatLafActive() {
        return flatLafActive;
    }

    /**
     * Retained alias for callers checking whether the modern L&amp;F is active.
     */
    public static boolean isMaterialActive() {
        return flatLafActive;
    }

    public static boolean isDarkMode() {
        return darkMode;
    }

    /**
     * Switches between Light and Dark FlatLaf themes at runtime and persists the choice.
     */
    public static void setDarkMode(boolean dark) {
        setDarkMode(dark, true);
    }

    /**
     * Switches between Light and Dark FlatLaf themes at runtime, optionally persisting the preference.
     */
    public static synchronized void setDarkMode(boolean dark, boolean persist) {
        if (!installed) {
            installed = true;
        }
        if (persist) {
            saveDarkPreference(dark);
        }
        applyLaf(dark);
        if (flatLafActive) {
            Runnable refreshUi = new Runnable() {
                @Override
                public void run() {
                    FlatLaf.updateUI();
                    for (Runnable listener : THEME_LISTENERS) {
                        try {
                            listener.run();
                        } catch (Throwable ignored) {
                        }
                    }
                }
            };
            if (SwingUtilities.isEventDispatchThread()) {
                refreshUi.run();
            } else {
                try {
                    SwingUtilities.invokeAndWait(refreshUi);
                } catch (Exception ignored) {
                }
            }
        }
    }

    public static void addThemeChangeListener(Runnable listener) {
        if (listener != null && !THEME_LISTENERS.contains(listener)) {
            THEME_LISTENERS.add(listener);
        }
    }

    public static void removeThemeChangeListener(Runnable listener) {
        THEME_LISTENERS.remove(listener);
    }

    private static boolean readSavedDarkPreference() {
        try {
            return Preferences.userNodeForPackage(ModernUiTheme.class).getBoolean(PREF_DARK_THEME, false);
        } catch (Throwable ignored) {
            return false;
        }
    }

    private static void saveDarkPreference(boolean dark) {
        try {
            Preferences.userNodeForPackage(ModernUiTheme.class).putBoolean(PREF_DARK_THEME, dark);
        } catch (Throwable ignored) {
        }
    }

    private static void applyLaf(boolean dark) {
        darkMode = dark;
        boolean remoteX11 = Main.isRemoteX11Session();
        if (remoteX11) {
            System.setProperty("flatlaf.useWindowDecorations", "false");
            UIManager.put("TitlePane.menuBarEmbedded", Boolean.FALSE);
        } else {
            UIManager.put("TitlePane.menuBarEmbedded", Boolean.TRUE);
        }

        configureCommonDefaults();
        configurePaletteDefaults(dark);

        boolean ok = dark ? FlatMacDarkLaf.setup() : FlatMacLightLaf.setup();
        if (ok) {
            flatLafActive = true;
        } else {
            flatLafActive = false;
            System.err.println("Notice: FlatLaf Look & Feel setup failed; keeping existing L&F.");
        }
    }

    private static void configureCommonDefaults() {
        Font baseFont = new Font("SansSerif", Font.PLAIN, 13);
        UIManager.put("defaultFont", baseFont);
        UIManager.put("Component.hideMnemonics", Boolean.TRUE);
        UIManager.put("Button.arc", 8);
        UIManager.put("Component.arc", 8);
        UIManager.put("TextComponent.arc", 8);
        UIManager.put("CheckBox.arc", 4);
        UIManager.put("Component.focusWidth", 1);
        UIManager.put("ScrollBar.showButtons", Boolean.FALSE);
        UIManager.put("ScrollBar.width", 10);
        UIManager.put("Button.defaultButtonFollowsFocus", Boolean.TRUE);
    }

    private static void configurePaletteDefaults(boolean dark) {
        if (dark) {
            UIManager.put("Panel.background", ui(DARK_WINDOW_BG));
            UIManager.put("RootPane.background", ui(DARK_WINDOW_BG));
            UIManager.put("TitlePane.background", ui(DARK_WINDOW_BG));
            UIManager.put("TitlePane.inactiveBackground", ui(DARK_WINDOW_BG));
            UIManager.put("MenuBar.background", ui(DARK_WINDOW_BG));
            UIManager.put("Separator.foreground", ui(DARK_BORDER));
            UIManager.put("Component.borderColor", ui(DARK_BORDER));
            UIManager.put("Component.focusedBorderColor", ui(ACCENT_BLUE));

            UIManager.put("TextField.background", ui(DARK_INPUT_BG));
            UIManager.put("TextField.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("TextField.caretForeground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("TextField.inactiveBackground", ui(DARK_INSPECTOR_BG));
            UIManager.put("FormattedTextField.background", ui(DARK_INPUT_BG));
            UIManager.put("FormattedTextField.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("FormattedTextField.caretForeground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("FormattedTextField.inactiveBackground", ui(DARK_INSPECTOR_BG));

            UIManager.put("Spinner.background", ui(DARK_INPUT_BG));
            UIManager.put("Spinner.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("Spinner.buttonBackground", ui(DARK_SURFACE_BG));
            UIManager.put("Spinner.buttonArrowColor", ui(DARK_TEXT_MUTED));

            UIManager.put("TextArea.background", ui(DARK_SURFACE_BG));
            UIManager.put("TextArea.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("TextArea.caretForeground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("TextPane.background", ui(DARK_SURFACE_BG));
            UIManager.put("TextPane.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("TextPane.caretForeground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("EditorPane.background", ui(DARK_SURFACE_BG));
            UIManager.put("EditorPane.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("EditorPane.caretForeground", ui(DARK_TEXT_PRIMARY));

            UIManager.put("ComboBox.background", ui(DARK_SURFACE_BG));
            UIManager.put("ComboBox.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("ComboBox.buttonBackground", ui(DARK_SURFACE_BG));
            UIManager.put("List.background", ui(DARK_SURFACE_BG));
            UIManager.put("List.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("Table.background", ui(DARK_SURFACE_BG));
            UIManager.put("Table.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("Tree.background", ui(DARK_SURFACE_BG));
            UIManager.put("Tree.foreground", ui(DARK_TEXT_PRIMARY));

            UIManager.put("Button.background", ui(DARK_SURFACE_BG));
            UIManager.put("Button.foreground", ui(DARK_TEXT_PRIMARY));
            UIManager.put("Button.hoverBackground", ui(new Color(0x34, 0x38, 0x40)));
            UIManager.put("Button.pressedBackground", ui(new Color(0x3E, 0x43, 0x4C)));
            UIManager.put("ToggleButton.background", ui(DARK_INSPECTOR_BG));
            UIManager.put("ToggleButton.foreground", ui(DARK_TEXT_MUTED));
            UIManager.put("ToggleButton.selectedBackground", ui(new Color(0x34, 0x38, 0x40)));
            UIManager.put("ToggleButton.selectedForeground", ui(DARK_TEXT_PRIMARY));
        } else {
            UIManager.put("Panel.background", ui(LIGHT_WINDOW_BG));
            UIManager.put("RootPane.background", ui(LIGHT_WINDOW_BG));
            UIManager.put("TitlePane.background", ui(LIGHT_WINDOW_BG));
            UIManager.put("TitlePane.inactiveBackground", ui(LIGHT_WINDOW_BG));
            UIManager.put("MenuBar.background", ui(LIGHT_WINDOW_BG));
            UIManager.put("Separator.foreground", ui(LIGHT_BORDER));
            UIManager.put("Component.borderColor", ui(LIGHT_BORDER));
            UIManager.put("Component.focusedBorderColor", ui(ACCENT_BLUE));

            UIManager.put("TextField.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("TextField.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("TextField.caretForeground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("TextField.inactiveBackground", ui(LIGHT_INSPECTOR_BG));
            UIManager.put("FormattedTextField.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("FormattedTextField.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("FormattedTextField.caretForeground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("FormattedTextField.inactiveBackground", ui(LIGHT_INSPECTOR_BG));

            UIManager.put("Spinner.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("Spinner.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("Spinner.buttonBackground", ui(LIGHT_WINDOW_BG));
            UIManager.put("Spinner.buttonArrowColor", ui(LIGHT_TEXT_MUTED));

            UIManager.put("TextArea.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("TextArea.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("TextArea.caretForeground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("TextPane.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("TextPane.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("TextPane.caretForeground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("EditorPane.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("EditorPane.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("EditorPane.caretForeground", ui(LIGHT_TEXT_PRIMARY));

            UIManager.put("ComboBox.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("ComboBox.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("ComboBox.buttonBackground", ui(LIGHT_WINDOW_BG));
            UIManager.put("List.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("List.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("Table.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("Table.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("Tree.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("Tree.foreground", ui(LIGHT_TEXT_PRIMARY));

            UIManager.put("Button.background", ui(LIGHT_SURFACE_BG));
            UIManager.put("Button.foreground", ui(LIGHT_TEXT_PRIMARY));
            UIManager.put("Button.hoverBackground", ui(new Color(0xE5, 0xE7, 0xEB)));
            UIManager.put("Button.pressedBackground", ui(new Color(0xD1, 0xD5, 0xDB)));
            UIManager.put("ToggleButton.background", ui(LIGHT_INSPECTOR_BG));
            UIManager.put("ToggleButton.foreground", ui(LIGHT_TEXT_MUTED));
            UIManager.put("ToggleButton.selectedBackground", ui(LIGHT_SURFACE_BG));
            UIManager.put("ToggleButton.selectedForeground", ui(LIGHT_TEXT_PRIMARY));
        }
    }

    private static ColorUIResource ui(Color c) {
        return new ColorUIResource(c);
    }

    public static Color getWindowBg() {
        return darkMode ? DARK_WINDOW_BG : LIGHT_WINDOW_BG;
    }

    public static Color getInspectorBg() {
        return darkMode ? DARK_INSPECTOR_BG : LIGHT_INSPECTOR_BG;
    }

    public static Color getSurfaceBg() {
        return darkMode ? DARK_SURFACE_BG : LIGHT_SURFACE_BG;
    }

    public static Color getInputBg() {
        return darkMode ? DARK_INPUT_BG : LIGHT_SURFACE_BG;
    }

    public static Color getBorderColor() {
        return darkMode ? DARK_BORDER : LIGHT_BORDER;
    }

    public static Color getTextPrimary() {
        return darkMode ? DARK_TEXT_PRIMARY : LIGHT_TEXT_PRIMARY;
    }

    public static Color getTextMuted() {
        return darkMode ? DARK_TEXT_MUTED : LIGHT_TEXT_MUTED;
    }

    public static Color getSelectionBg() {
        return darkMode ? DARK_SELECTION_BG : LIGHT_SELECTION_BG;
    }

    public static Color getDisabledBg() {
        return darkMode ? DISABLED_BG_DARK : DISABLED_BG;
    }

    public static Color getDisabledFg() {
        return darkMode ? DISABLED_FG_DARK : DISABLED_FG;
    }

    private static String toHex(Color c) {
        return String.format("#%02X%02X%02X", c.getRed(), c.getGreen(), c.getBlue());
    }

    public static void styleControlBar(JPanel panel, JMenuBar menuBar) {
        if (panel != null) {
            panel.setLayout(new GridLayout(4, 5, 6, 6));
            panel.setBackground(getInspectorBg());
            panel.setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createMatteBorder(1, 0, 0, 0, getBorderColor()),
                    BorderFactory.createEmptyBorder(8, 10, 8, 10)));
        }
        if (menuBar != null) {
            menuBar.setBackground(getWindowBg());
            menuBar.setBorder(BorderFactory.createMatteBorder(0, 0, 1, 0, getBorderColor()));
        }
    }

    public static void styleCompactParamCell(JPanel cell, JLabel label, JTextField field) {
        cell.setOpaque(false);
        cell.setLayout(new BorderLayout(6, 0));
        label.setForeground(getTextPrimary());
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
        button.setMargin(new Insets(6, 10, 6, 10));
        if (primary) {
            Font f = button.getFont();
            if (f != null && !f.isBold()) {
                button.setFont(f.deriveFont(Font.BOLD));
            }
            applySolidButtonStyle(button, ACCENT_BLUE, ACCENT_BLUE_HOVER, ACCENT_BLUE_PRESSED, Color.WHITE);
        } else {
            button.putClientProperty(FlatClientProperties.STYLE, null);
            button.setBackground(UIManager.getColor("Button.background"));
            button.setForeground(UIManager.getColor("Button.foreground"));
        }
    }

    public static void styleRunStateButton(AbstractButton button, RunButtonState state) {
        button.setFocusPainted(false);
        button.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        button.setMargin(new Insets(6, 10, 6, 10));
        Font currentFont = button.getFont();
        if (currentFont != null && !currentFont.isBold()) {
            button.setFont(currentFont.deriveFont(Font.BOLD));
        }
        switch (state) {
            case STOP:
                applySolidButtonStyle(button, ACCENT_RED, ACCENT_RED_HOVER, ACCENT_RED_PRESSED, Color.WHITE);
                button.setIcon(StudioIcons.of(StudioIcons.Kind.STOP, 13, Color.WHITE));
                break;
            case RESUME:
                applySolidButtonStyle(button, ACCENT_GREEN, ACCENT_GREEN_HOVER, ACCENT_GREEN_PRESSED, Color.WHITE);
                button.setIcon(StudioIcons.of(StudioIcons.Kind.PLAY, 13, Color.WHITE));
                break;
            case START:
            default:
                applySolidButtonStyle(button, ACCENT_BLUE, ACCENT_BLUE_HOVER, ACCENT_BLUE_PRESSED, Color.WHITE);
                button.setIcon(StudioIcons.of(StudioIcons.Kind.PLAY, 13, Color.WHITE));
                break;
        }
        button.setIconTextGap(6);
    }

    private static void applySolidButtonStyle(
            AbstractButton button,
            Color baseBg,
            Color hoverBg,
            Color pressedBg,
            Color fgColor) {
        Color disBg = getDisabledBg();
        Color disFg = getDisabledFg();
        String style = "background: " + toHex(baseBg)
                + "; foreground: " + toHex(fgColor)
                + "; hoverBackground: " + toHex(hoverBg)
                + "; pressedBackground: " + toHex(pressedBg)
                + "; disabledBackground: " + toHex(disBg)
                + "; disabledText: " + toHex(disFg)
                + "; borderWidth: 0; focusWidth: 1; arc: 8";
        button.putClientProperty(FlatClientProperties.STYLE, style);
        button.setBackground(baseBg);
        button.setForeground(fgColor);
        button.setOpaque(false);
        button.repaint();
    }

    public static void styleSegmentedToggle(AbstractButton toggle) {
        toggle.setFocusPainted(false);
        toggle.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        toggle.setMargin(new Insets(5, 8, 5, 8));
        toggle.setIconTextGap(6);
        String style = darkMode
                ? "background: #1E1F22; foreground: #9CA3AF; selectedBackground: #343840; "
                        + "selectedForeground: #FFFFFF; hoverBackground: #2B2E34; borderWidth: 0; arc: 7"
                : "background: #E5E7EB; foreground: #4B5563; selectedBackground: #FFFFFF; "
                        + "selectedForeground: #111827; hoverBackground: #EEF0F3; borderWidth: 0; arc: 7";
        toggle.putClientProperty(FlatClientProperties.STYLE, style);
    }

    public static void styleCheckBox(JCheckBox checkBox) {
        checkBox.setOpaque(false);
        checkBox.setForeground(getTextPrimary());
        checkBox.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        checkBox.setBorder(BorderFactory.createEmptyBorder(2, 2, 2, 2));
    }

    public static void styleTextField(JTextField field, boolean readOnly) {
        field.setForeground(ui(readOnly ? getTextMuted() : getTextPrimary()));
        field.setBackground(ui(readOnly ? getInspectorBg() : getInputBg()));
        field.setCaretColor(ui(getTextPrimary()));
        field.setMargin(new Insets(4, 8, 4, 8));
        if (readOnly) {
            field.setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createLineBorder(getBorderColor(), 1),
                    BorderFactory.createEmptyBorder(3, 6, 3, 6)));
        }
    }

    public static void styleDialogHeader(JTextField headerField) {
        headerField.setEditable(false);
        headerField.setBackground(darkMode ? DARK_INSPECTOR_BG : ACCENT_DARK);
        headerField.setForeground(Color.WHITE);
        headerField.setFont(headerField.getFont().deriveFont(Font.BOLD, 15f));
        headerField.setHorizontalAlignment(JTextField.CENTER);
        headerField.setBorder(BorderFactory.createEmptyBorder(10, 14, 10, 14));
    }

    public static void styleDialogTextArea(JTextArea area, JScrollPane scrollPane, int width, int height) {
        area.setEditable(false);
        area.setLineWrap(true);
        area.setWrapStyleWord(true);
        area.setBackground(ui(getSurfaceBg()));
        area.setForeground(ui(getTextPrimary()));
        area.setCaretColor(ui(getTextPrimary()));
        area.setFont(new Font("SansSerif", Font.PLAIN, 13));
        area.setMargin(new Insets(12, 14, 12, 14));
        if (scrollPane != null) {
            scrollPane.setPreferredSize(new Dimension(width, height));
            scrollPane.setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createEmptyBorder(8, 10, 8, 10),
                    BorderFactory.createLineBorder(getBorderColor(), 1)));
            scrollPane.getViewport().setBackground(ui(getSurfaceBg()));
        }
    }

    public static void styleFooterPanel(JPanel footer, JButton closeButton) {
        footer.setBackground(getInspectorBg());
        footer.setBorder(BorderFactory.createCompoundBorder(
                BorderFactory.createMatteBorder(1, 0, 0, 0, getBorderColor()),
                BorderFactory.createEmptyBorder(8, 10, 8, 10)));
        if (closeButton != null) {
            styleToolbarButton(closeButton, true);
        }
    }

    public static void styleContentPanel(JComponent component) {
        component.setBackground(getWindowBg());
        component.setBorder(BorderFactory.createEmptyBorder(10, 12, 10, 12));
    }

    public static void stylePrimaryButton(AbstractButton button) {
        styleToolbarButton(button, true);
    }

    public static void styleSecondaryButton(AbstractButton button) {
        styleToolbarButton(button, false);
    }
}
