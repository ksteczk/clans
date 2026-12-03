package clans.gui;

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.GridLayout;
import java.awt.Insets;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.event.FocusAdapter;
import java.awt.event.FocusEvent;
import java.awt.event.KeyEvent;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.List;

import javax.swing.BorderFactory;
import javax.swing.Box;
import javax.swing.BoxLayout;
import javax.swing.ButtonGroup;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComponent;
import javax.swing.JFormattedTextField;
import javax.swing.JLabel;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JSeparator;
import javax.swing.JSpinner;
import javax.swing.JTextField;
import javax.swing.JToggleButton;
import javax.swing.ScrollPaneConstants;
import javax.swing.SpinnerNumberModel;
import javax.swing.event.ChangeEvent;
import javax.swing.event.ChangeListener;
import javax.swing.plaf.ColorUIResource;

import com.formdev.flatlaf.FlatClientProperties;

import clans.model.ClusterData;

/**
 * Right-hand "Scientific Studio" Inspector sidebar hosting Primary Actions, Navigation &amp; Selection,
 * E/P-value Filtering, Display checkboxes, and live 2-column Physics parameter spinners.
 */
public class InspectorPanel extends JPanel {

    private static final long serialVersionUID = 1L;
    private static final int SIDEBAR_WIDTH = 286;

    private final JLabel headerTitleLabel;
    private final JButton themeToggleButton;
    private final List<JLabel> sectionHeaders = new ArrayList<JLabel>();
    private final List<JLabel> fieldLabels = new ArrayList<JLabel>();

    private final JButton initializeButton;
    private final JButton startStopResumeButton;
    private final JToggleButton selectModeToggle;
    private final JToggleButton moveModeToggle;
    private final JButton zoomSelectedButton;
    private final JButton resetZoomButton;
    private final JButton selectionButton;
    private final JButton showSelectedButton;

    private final JLabel filterFieldLabel;
    private final JTextField thresholdField;
    private final JButton applyFilterButton;
    private final JLabel worstFilterCaptionLabel;

    private final JCheckBox showNamesCheckbox;
    private final JCheckBox showNumbersCheckbox;
    private final JCheckBox showConnectionsCheckbox;

    private final JPanel segmentedWrapper;
    private final JSpinner attFactorSpinner;
    private final JSpinner attExpSpinner;
    private final JSpinner repFactorSpinner;
    private final JSpinner repExpSpinner;
    private final JSpinner minAttractSpinner;
    private final JSpinner maxMoveSpinner;

    private boolean syncing = false;
    private final Runnable onPhysicsChanged;
    private final Runnable onThemeToggle;

    public InspectorPanel(
            JButton initializeButton,
            JButton startStopResumeButton,
            JToggleButton selectionOrMovementModeButton,
            JButton zoomOnSelectedButton,
            JButton resetZoomButton,
            JButton selectionButton,
            JButton showSelectedButton,
            final JButton setThresholdButton,
            JTextField thresholdField,
            JCheckBox showNamesCheckbox,
            JCheckBox showNumbersCheckbox,
            JCheckBox showConnectionsCheckbox,
            Runnable onPhysicsChanged,
            Runnable onThemeToggle) {

        this.initializeButton = initializeButton;
        this.startStopResumeButton = startStopResumeButton;
        this.selectModeToggle = selectionOrMovementModeButton;
        this.zoomSelectedButton = zoomOnSelectedButton;
        this.resetZoomButton = resetZoomButton;
        this.selectionButton = selectionButton;
        this.showSelectedButton = showSelectedButton;
        this.thresholdField = thresholdField;
        this.showNamesCheckbox = showNamesCheckbox;
        this.showNumbersCheckbox = showNumbersCheckbox;
        this.showConnectionsCheckbox = showConnectionsCheckbox;
        this.onPhysicsChanged = onPhysicsChanged;
        this.onThemeToggle = onThemeToggle;

        setLayout(new GridBagLayout());
        setBorder(BorderFactory.createEmptyBorder(12, 12, 14, 12));

        GridBagConstraints gbc = new GridBagConstraints();
        gbc.gridx = 0;
        gbc.gridy = 0;
        gbc.weightx = 1.0;
        gbc.fill = GridBagConstraints.HORIZONTAL;
        gbc.anchor = GridBagConstraints.NORTHWEST;

        // Header row: Inspector title + Sun/Moon Light/Dark theme switch
        JPanel headerRow = new JPanel(new BorderLayout(8, 0));
        headerRow.setOpaque(false);
        headerTitleLabel = new JLabel("Inspector");
        headerTitleLabel.setFont(headerTitleLabel.getFont().deriveFont(Font.BOLD, 13f));
        headerRow.add(headerTitleLabel, BorderLayout.WEST);

        themeToggleButton = new JButton();
        themeToggleButton.setFocusPainted(false);
        themeToggleButton.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        themeToggleButton.putClientProperty(FlatClientProperties.STYLE, "arc: 8; borderWidth: 0; margin: 4,6,4,6");
        themeToggleButton.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                if (InspectorPanel.this.onThemeToggle != null) {
                    InspectorPanel.this.onThemeToggle.run();
                }
            }
        });
        headerRow.add(themeToggleButton, BorderLayout.EAST);
        gbc.insets = new Insets(0, 0, 10, 0);
        add(headerRow, gbc);

        // Section 1: Primary Actions (Initialize | Start run)
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 10, 0);
        initializeButton.setIcon(StudioIcons.of(StudioIcons.Kind.ROTATE_CCW, 14));
        initializeButton.setIconTextGap(6);
        JPanel primaryRow = new JPanel(new GridLayout(1, 2, 8, 0));
        primaryRow.setOpaque(false);
        primaryRow.add(initializeButton);
        primaryRow.add(startStopResumeButton);
        add(primaryRow, gbc);

        // Section 2: Navigation & Selection
        addSectionDivider(gbc, "Navigation & Selection");

        moveModeToggle = new JToggleButton("Move");
        moveModeToggle.setIcon(StudioIcons.of(StudioIcons.Kind.HAND, 13));
        selectModeToggle.setText("Select");
        selectModeToggle.setIcon(StudioIcons.of(StudioIcons.Kind.MOUSE_POINTER, 13));
        moveModeToggle.setToolTipText("Rotate, pan, or drag selected sequences");
        selectModeToggle.setToolTipText("Drag rectangle to select sequences (Alt+V)");

        ButtonGroup navGroup = new ButtonGroup();
        navGroup.add(selectModeToggle);
        navGroup.add(moveModeToggle);
        syncNavigationMode(selectModeToggle.isSelected());

        // Forward clicks on Move to trigger selectionOrMovementModeButton's listeners reliably
        moveModeToggle.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                // ButtonGroup already deselected selectModeToggle; notify ProgramWindow listener logic
                for (ActionListener al : selectModeToggle.getActionListeners()) {
                    al.actionPerformed(new ActionEvent(selectModeToggle, ActionEvent.ACTION_PERFORMED, "move"));
                }
            }
        });

        segmentedWrapper = new JPanel(new GridLayout(1, 2, 3, 0));
        segmentedWrapper.setBorder(BorderFactory.createEmptyBorder(3, 3, 3, 3));
        segmentedWrapper.add(selectModeToggle);
        segmentedWrapper.add(moveModeToggle);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 8, 0);
        add(segmentedWrapper, gbc);

        zoomSelectedButton.setIcon(StudioIcons.of(StudioIcons.Kind.ZOOM_IN, 13));
        zoomSelectedButton.setIconTextGap(5);
        resetZoomButton.setIcon(StudioIcons.of(StudioIcons.Kind.ROTATE_CCW, 13));
        resetZoomButton.setIconTextGap(5);

        JPanel navGrid = new JPanel(new GridLayout(2, 2, 6, 6));
        navGrid.setOpaque(false);
        navGrid.add(zoomSelectedButton);
        navGrid.add(resetZoomButton);
        navGrid.add(selectionButton);
        navGrid.add(showSelectedButton);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 10, 0);
        add(navGrid, gbc);

        // Section 3: Filter
        addSectionDivider(gbc, "Filter");

        filterFieldLabel = new JLabel("P-values better than");
        filterFieldLabel.setFont(filterFieldLabel.getFont().deriveFont(Font.PLAIN, 12f));
        fieldLabels.add(filterFieldLabel);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 4, 0);
        add(filterFieldLabel, gbc);

        applyFilterButton = new JButton(StudioIcons.of(StudioIcons.Kind.CHECK, 13));
        applyFilterButton.setToolTipText("Apply P-value/score cutoff (Alt+B)");
        applyFilterButton.setMnemonic(KeyEvent.VK_B);
        applyFilterButton.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        applyFilterButton.setFocusPainted(false);
        applyFilterButton.putClientProperty(FlatClientProperties.STYLE,
                "arc: 6; borderWidth: 0; margin: 2,6,2,6");
        applyFilterButton.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                setThresholdButton.doClick();
            }
        });
        thresholdField.putClientProperty(FlatClientProperties.TEXT_FIELD_TRAILING_COMPONENT, applyFilterButton);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 3, 0);
        add(thresholdField, gbc);

        worstFilterCaptionLabel = new JLabel("Active worst: 1");
        worstFilterCaptionLabel.setFont(worstFilterCaptionLabel.getFont().deriveFont(Font.PLAIN, 11.5f));
        fieldLabels.add(worstFilterCaptionLabel);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 10, 0);
        add(worstFilterCaptionLabel, gbc);

        // Section 4: Display
        addSectionDivider(gbc, "Display");

        showNamesCheckbox.setText("Show names");
        showNumbersCheckbox.setText("Show numbers");
        showConnectionsCheckbox.setText("Show connections");

        JPanel displayStack = new JPanel();
        displayStack.setOpaque(false);
        displayStack.setLayout(new BoxLayout(displayStack, BoxLayout.Y_AXIS));
        showNamesCheckbox.setAlignmentX(Component.LEFT_ALIGNMENT);
        showNumbersCheckbox.setAlignmentX(Component.LEFT_ALIGNMENT);
        showConnectionsCheckbox.setAlignmentX(Component.LEFT_ALIGNMENT);
        displayStack.add(showNamesCheckbox);
        displayStack.add(Box.createVerticalStrut(3));
        displayStack.add(showNumbersCheckbox);
        displayStack.add(Box.createVerticalStrut(3));
        displayStack.add(showConnectionsCheckbox);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 10, 0);
        add(displayStack, gbc);

        // Section 5: Physics (Forces)
        addSectionDivider(gbc, "Physics (Forces)");

        attFactorSpinner = createDoubleSpinner(10.0, 0.0, 1_000_000.0, 0.5, "0.####", "Attraction factor (attfactor)");
        attExpSpinner = createIntSpinner(1, 0, 20, 1, "Attraction distance exponent (attvalpow)");
        repFactorSpinner = createDoubleSpinner(5.0, 0.0, 1_000_000.0, 0.5, "0.####", "Repulsion factor (repfactor)");
        repExpSpinner = createIntSpinner(1, 0, 20, 1, "Repulsion distance exponent (repvalpow)");
        minAttractSpinner = createDoubleSpinner(1.0, 0.0, 1_000_000.0, 0.1, "0.####", "Minimum attraction to origin (minattract)");
        maxMoveSpinner = createDoubleSpinner(0.01, 0.00001, 100.0, 0.005, "0.#####", "Maximum distance a node can move per round");

        JPanel physicsGrid = new JPanel(new GridLayout(3, 2, 8, 6));
        physicsGrid.setOpaque(false);
        physicsGrid.add(createSpinnerCell("Attract val", attFactorSpinner));
        physicsGrid.add(createSpinnerCell("Attract exp", attExpSpinner));
        physicsGrid.add(createSpinnerCell("Repulse val", repFactorSpinner));
        physicsGrid.add(createSpinnerCell("Repulse exp", repExpSpinner));
        physicsGrid.add(createSpinnerCell("Min attract", minAttractSpinner));
        physicsGrid.add(createSpinnerCell("Max move", maxMoveSpinner));

        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 4, 0);
        add(physicsGrid, gbc);

        // Bottom vertical spacer
        gbc.gridy++;
        gbc.weighty = 1.0;
        gbc.fill = GridBagConstraints.BOTH;
        add(Box.createVerticalGlue(), gbc);

        refreshTheme();
    }

    private void addSectionDivider(GridBagConstraints gbc, String title) {
        gbc.gridy++;
        gbc.insets = new Insets(2, 0, 8, 0);
        add(new JSeparator(), gbc);

        JLabel label = new JLabel(title);
        label.setFont(label.getFont().deriveFont(Font.BOLD, 12f));
        sectionHeaders.add(label);
        gbc.gridy++;
        gbc.insets = new Insets(0, 0, 6, 0);
        add(label, gbc);
    }

    private JPanel createSpinnerCell(String caption, JSpinner spinner) {
        JPanel cell = new JPanel(new BorderLayout(0, 3));
        cell.setOpaque(false);
        JLabel label = new JLabel(caption);
        label.setFont(label.getFont().deriveFont(Font.PLAIN, 11.5f));
        label.setToolTipText(spinner.getToolTipText());
        fieldLabels.add(label);
        cell.add(label, BorderLayout.NORTH);
        cell.add(spinner, BorderLayout.CENTER);
        return cell;
    }

    private JSpinner createDoubleSpinner(double init, double min, double max, double step, String pattern, String tooltip) {
        SpinnerNumberModel model = new SpinnerNumberModel(init, min, max, step);
        JSpinner spinner = new JSpinner(model);
        JSpinner.NumberEditor editor = new JSpinner.NumberEditor(spinner, pattern);
        JFormattedTextField tf = editor.getTextField();
        tf.setHorizontalAlignment(JTextField.LEFT);
        if (tf.getFormatter() instanceof javax.swing.text.DefaultFormatter) {
            javax.swing.text.DefaultFormatter fmt = (javax.swing.text.DefaultFormatter) tf.getFormatter();
            fmt.setCommitsOnValidEdit(true);
            fmt.setAllowsInvalid(true);
        }
        spinner.setEditor(editor);
        spinner.setToolTipText(tooltip);
        wireSpinnerListeners(spinner, tf);
        return spinner;
    }

    private JSpinner createIntSpinner(int init, int min, int max, int step, String tooltip) {
        SpinnerNumberModel model = new SpinnerNumberModel(init, min, max, step);
        JSpinner spinner = new JSpinner(model);
        JSpinner.NumberEditor editor = new JSpinner.NumberEditor(spinner, "#0");
        JFormattedTextField tf = editor.getTextField();
        tf.setHorizontalAlignment(JTextField.LEFT);
        if (tf.getFormatter() instanceof javax.swing.text.DefaultFormatter) {
            javax.swing.text.DefaultFormatter fmt = (javax.swing.text.DefaultFormatter) tf.getFormatter();
            fmt.setCommitsOnValidEdit(true);
            fmt.setAllowsInvalid(true);
        }
        spinner.setEditor(editor);
        spinner.setToolTipText(tooltip);
        wireSpinnerListeners(spinner, tf);
        return spinner;
    }

    private void wireSpinnerListeners(final JSpinner spinner, final JFormattedTextField tf) {
        spinner.addChangeListener(new ChangeListener() {
            @Override
            public void stateChanged(ChangeEvent e) {
                if (!syncing && onPhysicsChanged != null) {
                    onPhysicsChanged.run();
                }
            }
        });
        tf.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                commitSpinnerEdit(spinner);
            }
        });
        tf.addFocusListener(new FocusAdapter() {
            @Override
            public void focusLost(FocusEvent e) {
                commitSpinnerEdit(spinner);
            }
        });
    }

    private void commitSpinnerEdit(JSpinner spinner) {
        if (syncing) {
            return;
        }
        try {
            spinner.commitEdit();
            if (onPhysicsChanged != null) {
                onPhysicsChanged.run();
            }
        } catch (ParseException ignored) {
        }
    }

    /**
     * Wraps this Inspector sidebar in a borderless vertical {@link JScrollPane} with fixed ~286px width.
     */
    public JScrollPane wrapInScrollPane() {
        JScrollPane scroll = new JScrollPane(
                this,
                ScrollPaneConstants.VERTICAL_SCROLLBAR_AS_NEEDED,
                ScrollPaneConstants.HORIZONTAL_SCROLLBAR_NEVER);
        scroll.setBorder(BorderFactory.createMatteBorder(0, 1, 0, 0, ModernUiTheme.getBorderColor()));
        scroll.getVerticalScrollBar().setUnitIncrement(16);
        scroll.setPreferredSize(new Dimension(SIDEBAR_WIDTH, 560));
        scroll.setMinimumSize(new Dimension(250, 320));
        return scroll;
    }

    public void syncFromModel(ClusterData data) {
        if (data == null) {
            return;
        }
        syncing = true;
        try {
            attFactorSpinner.setValue(Double.valueOf(data.attfactor));
            attExpSpinner.setValue(Integer.valueOf(data.attvalpow));
            repFactorSpinner.setValue(Double.valueOf(data.repfactor));
            repExpSpinner.setValue(Integer.valueOf(data.repvalpow));
            minAttractSpinner.setValue(Double.valueOf(data.minattract));
            maxMoveSpinner.setValue(Double.valueOf(data.maxmove));
        } finally {
            syncing = false;
        }
    }

    public void applyPhysicsToModel(ClusterData data) {
        if (data == null || syncing) {
            return;
        }
        data.attfactor = ((Number) attFactorSpinner.getValue()).floatValue();
        data.attvalpow = ((Number) attExpSpinner.getValue()).intValue();
        data.repfactor = ((Number) repFactorSpinner.getValue()).floatValue();
        data.repvalpow = ((Number) repExpSpinner.getValue()).intValue();
        data.minattract = ((Number) minAttractSpinner.getValue()).doubleValue();
        data.maxmove = ((Number) maxMoveSpinner.getValue()).floatValue();
    }

    public void syncNavigationMode(boolean selectMode) {
        if (selectMode) {
            selectModeToggle.setSelected(true);
        } else {
            moveModeToggle.setSelected(true);
        }
    }

    public void setControlsEnabled(boolean enabled) {
        setTreeEnabled(this, enabled);
        themeToggleButton.setEnabled(true);
    }

    private static void setTreeEnabled(java.awt.Container container, boolean enabled) {
        for (int i = 0; i < container.getComponentCount(); i++) {
            Component comp = container.getComponent(i);
            comp.setEnabled(enabled);
            if (comp instanceof java.awt.Container) {
                setTreeEnabled((java.awt.Container) comp, enabled);
            }
        }
    }

    public void setFilterPrompt(String promptText) {
        filterFieldLabel.setText(promptText);
    }

    public void setWorstFilterValue(String value) {
        worstFilterCaptionLabel.setText("Active worst: " + value);
        worstFilterCaptionLabel.setToolTipText("Worst (highest E/P-value or lowest score) currently active: " + value);
    }

    public void refreshTheme() {
        boolean dark = ModernUiTheme.isDarkMode();
        setBackground(ModernUiTheme.getInspectorBg());
        headerTitleLabel.setForeground(ModernUiTheme.getTextPrimary());

        for (JLabel h : sectionHeaders) {
            h.setForeground(ModernUiTheme.getTextMuted());
        }
        for (JLabel fl : fieldLabels) {
            fl.setForeground(ModernUiTheme.getTextMuted());
        }

        themeToggleButton.setBackground(null);
        themeToggleButton.setForeground(null);
        themeToggleButton.putClientProperty(FlatClientProperties.STYLE, dark
                ? "arc: 8; borderWidth: 0; margin: 4,6,4,6; background: #232529; hoverBackground: #343840; pressedBackground: #3E434C"
                : "arc: 8; borderWidth: 0; margin: 4,6,4,6; background: #F8F9FA; hoverBackground: #E5E7EB; pressedBackground: #D1D5DB");
        themeToggleButton.setIcon(StudioIcons.of(
                dark ? StudioIcons.Kind.SUN : StudioIcons.Kind.MOON,
                14));
        themeToggleButton.setToolTipText(dark ? "Switch to Light theme" : "Switch to Dark theme");

        applyFilterButton.setBackground(null);
        applyFilterButton.setForeground(null);
        applyFilterButton.putClientProperty(FlatClientProperties.STYLE, dark
                ? "arc: 6; borderWidth: 0; margin: 2,6,2,6; background: #1E1F22; hoverBackground: #343840; pressedBackground: #3E434C"
                : "arc: 6; borderWidth: 0; margin: 2,6,2,6; background: #FFFFFF; hoverBackground: #E5E7EB; pressedBackground: #D1D5DB");
        applyFilterButton.setIcon(StudioIcons.of(StudioIcons.Kind.CHECK, 13));

        refreshInputField(thresholdField);
        refreshSpinner(attFactorSpinner);
        refreshSpinner(attExpSpinner);
        refreshSpinner(repFactorSpinner);
        refreshSpinner(repExpSpinner);
        refreshSpinner(minAttractSpinner);
        refreshSpinner(maxMoveSpinner);

        Color segBg = dark ? ModernUiTheme.DARK_WINDOW_BG : new Color(0xE5, 0xE7, 0xEB);
        segmentedWrapper.setBackground(segBg);
        segmentedWrapper.putClientProperty(FlatClientProperties.STYLE, "arc: 8");
        ModernUiTheme.styleSegmentedToggle(selectModeToggle);
        ModernUiTheme.styleSegmentedToggle(moveModeToggle);

        ModernUiTheme.styleToolbarButton(initializeButton, false);
        ModernUiTheme.styleToolbarButton(zoomSelectedButton, false);
        ModernUiTheme.styleToolbarButton(resetZoomButton, false);
        ModernUiTheme.styleToolbarButton(selectionButton, false);
        ModernUiTheme.styleToolbarButton(showSelectedButton, false);
        ModernUiTheme.styleCheckBox(showNamesCheckbox);
        ModernUiTheme.styleCheckBox(showNumbersCheckbox);
        ModernUiTheme.styleCheckBox(showConnectionsCheckbox);

        if (getParent() instanceof javax.swing.JViewport && getParent().getParent() instanceof JScrollPane) {
            JScrollPane sp = (JScrollPane) getParent().getParent();
            sp.setBorder(BorderFactory.createMatteBorder(0, 1, 0, 0, ModernUiTheme.getBorderColor()));
        }
        revalidate();
        repaint();
    }

    private static void refreshInputField(JTextField field) {
        if (field == null) {
            return;
        }
        ColorUIResource bg = new ColorUIResource(ModernUiTheme.getInputBg());
        ColorUIResource fg = new ColorUIResource(ModernUiTheme.getTextPrimary());
        field.setBackground(bg);
        field.setForeground(fg);
        field.setCaretColor(fg);
        field.repaint();
    }

    private static void refreshSpinner(JSpinner spinner) {
        if (spinner == null) {
            return;
        }
        ColorUIResource bg = new ColorUIResource(ModernUiTheme.getInputBg());
        ColorUIResource fg = new ColorUIResource(ModernUiTheme.getTextPrimary());
        spinner.setBackground(bg);
        spinner.setForeground(fg);
        JComponent editor = spinner.getEditor();
        if (editor instanceof JSpinner.DefaultEditor) {
            JFormattedTextField tf = ((JSpinner.DefaultEditor) editor).getTextField();
            tf.setBackground(bg);
            tf.setForeground(fg);
            tf.setCaretColor(fg);
        }
        spinner.repaint();
    }
}
