package clans;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;

import clans.io.BlastTempFiles;
import clans.io.BlastVersion2;
import clans.model.ClusterData;
import clans.model.proteins.MinimalHsp;

/**
 * Unit tests for CLI defaults/flags, BLAST cache file derivation, About text, and sequence-addition hit merging.
 */
public class CliAndBlastUnitTest {

    @AfterEach
    public void resetMainState() {
        Main.resetDefaults();
    }

    @Test
    public void defaultsUseBlastPlusMtMode1AndFixMomentumTrue() {
        Main.resetDefaults();
        Main.resolveDerivedDefaults();

        assertTrue(Main.fixMomentum, "fixMomentum should default to true");
        assertEquals(1, Main.mtMode, "mt_mode should default to 1 (split by queries)");
        assertFalse(Main.useLegacyBlast, "BLAST+ should be used by default");
        assertEquals("blastp ", Main.blastpath);
        assertEquals("makeblastdb -dbtype prot", Main.formatdbpath);
        assertEquals("tmpblasthsp_stdin.txt", Main.saveblastname);
    }

    @Test
    public void blastpgpFlagSwitchesToLegacyBlastAndFormatdbAndSupportsOptOut() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-blastpgp", "-infile", "/data/test/kinases.fasta" }));
        Main.resolveDerivedDefaults();

        assertTrue(Main.useLegacyBlast);
        assertEquals("blastpgp", Main.blastpath);
        assertEquals("formatdb -p T", Main.formatdbpath);
        assertEquals("tmpblasthsp_kinases.txt", Main.saveblastname);

        // Explicit -blastpgp F reverts to BLAST+
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-blastpgp", "F", "-mt_mode", "2" }));
        Main.resolveDerivedDefaults();
        assertFalse(Main.useLegacyBlast);
        assertEquals("blastp ", Main.blastpath);
        assertEquals("makeblastdb -dbtype prot", Main.formatdbpath);
        assertEquals(2, Main.mtMode);
    }

    @Test
    public void cliParsingValidatesMtModeFixMomentumTmpblasthspAndMaxEnrichSeqs() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-fixmomentum", "F",
                "-mt_mode", "0",
                "-tmpblasthsp", "/tmp/custom_cache.txt",
                "-maxenrichseqsnum", "42",
                "-gatherseqseval", "1e-12"
        }));
        Main.resolveDerivedDefaults();

        assertFalse(Main.fixMomentum);
        assertEquals(0, Main.mtMode);
        assertEquals("/tmp/custom_cache.txt", Main.saveblastname);
        assertEquals(42, Main.maxenrichseqsnum);
        assertEquals(1e-12, Main.gatherseqseval, 1e-20);

        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-mt_mode", "3" }), "Out-of-range mt_mode should fail");
    }

    @Test
    public void tmpblasthspNameDerivedCleanlyForSingleAndAddSeqProjects() {
        assertEquals("tmpblasthsp_my_proteins.txt",
                BlastTempFiles.defaultSaveBlastName("/home/user/my proteins.fasta", "", ""));
        assertEquals("tmpblasthsp_base+extra.txt",
                BlastTempFiles.defaultSaveBlastName("stdin", "dir/base.clans", "dir2/extra.fa"));

        String p1 = BlastTempFiles.newRunPrefix();
        String p2 = BlastTempFiles.newRunPrefix();
        assertNotEquals(p1, p2);
    }

    @Test
    public void mergeAddedSequenceHitsPreservesAllOldHitsAndMirrorsOneWayWithoutDuplicates() {
        // Test case where oldHits.length (5) > readelements (3), which crashed original Blast.java
        MinimalHsp[] oldHits = {
                new MinimalHsp(0, 1, 1e-10),
                new MinimalHsp(1, 0, 1e-10),
                new MinimalHsp(0, 2, 1e-8),
                new MinimalHsp(2, 0, 1e-8),
                new MinimalHsp(1, 2, 1e-6)
        };
        MinimalHsp[] newHits = {
                new MinimalHsp(3, 1, 1e-12), // new -> old
                new MinimalHsp(3, 4, 1e-15), // new -> new
                new MinimalHsp(4, 3, 1e-15)  // new -> new
        };

        // exhaustive == 0 mirrors new->old into old->new
        MinimalHsp[] mergedOneWay = BlastVersion2.mergeAddedSequenceHits(oldHits, newHits, 3, true);
        assertEquals(9, mergedOneWay.length);

        // exhaustive == 1 keeps only explicit hits touching new sequences without extra mirroring
        MinimalHsp[] mergedBackval = BlastVersion2.mergeAddedSequenceHits(oldHits, newHits, 3, false);
        assertEquals(8, mergedBackval.length);
    }

    @Test
    public void helpTextAndAboutTextContainRequiredDetails() {
        String help = Main.buildUsageHelpText();
        assertEquals("0.2.0", Main.APP_VERSION);
        assertTrue(help.contains("0.2.0"));
        assertTrue(help.contains("-help"));
        assertTrue(help.contains("-fixmomentum"));
        assertTrue(help.contains("-blastpgp"));
        assertTrue(help.contains("-mt_mode"));
        assertTrue(help.contains("-tmpblasthsp"));

        String about = clans.gui.WindowAbout.buildAboutText();
        assertTrue(about.contains("0.2.0"));
        assertFalse(about.contains("Last code modification"));
        assertTrue(about.contains("BLAST+"));
        assertTrue(about.contains("Fruchterman-Reingold"));
    }

    @Test
    public void remoteX11DetectionMatchesSshAndForwardedDisplays() {
        assertTrue(Main.isRemoteX11Session("Linux", "10.0.0.1 1234 10.0.0.2 22", null, "localhost:10.0"));
        assertTrue(Main.isRemoteX11Session("Linux", null, null, "127.0.0.1:10.0"));
        assertFalse(Main.isRemoteX11Session("Linux", null, null, ":0"));
        assertFalse(Main.isRemoteX11Session("Linux", "10.0.0.1 1234 10.0.0.2 22", null, null));
        assertFalse(Main.isRemoteX11Session("Windows 11", "10.0.0.1 1234 10.0.0.2 22", null, "localhost:10.0"));
    }

    @Test
    public void iterationsThreadWithCoalescedEdtUpdatesCompletes6500RoundsSafely() throws Exception {
        System.setProperty("java.awt.headless", "true");
        clans.gui.ModernUiTheme.installOnce();

        clans.model.ClusterData data = new clans.model.ClusterData(
                new MinimalHsp[0],
                new clans.model.proteins.AminoAcidSequence[0],
                new String[0],
                new java.util.HashMap<>(),
                10.0, 0.1, -1f, 0, 2, false, "", "blastp ", true, "makeblastdb -dbtype prot",
                new String[0], new StringBuffer(), "tests/data/0_tiny.clans");
        data.nographics = false;
        data.load_clans_file("tests/data/0_tiny.clans");
        data.setRoundsLimit(6500);

        javax.swing.JTextField roundField = new javax.swing.JTextField("Round: 0");
        roundField.setSize(120, 28);
        java.awt.image.BufferedImage canvas = new java.awt.image.BufferedImage(400, 300,
                java.awt.image.BufferedImage.TYPE_INT_ARGB);

        java.util.concurrent.atomic.AtomicInteger edtErrors = new java.util.concurrent.atomic.AtomicInteger();
        java.util.concurrent.atomic.AtomicInteger paintedFrames = new java.util.concurrent.atomic.AtomicInteger();
        java.util.concurrent.atomic.AtomicInteger latestRound = new java.util.concurrent.atomic.AtomicInteger();
        java.util.concurrent.atomic.AtomicBoolean flushScheduled = new java.util.concurrent.atomic.AtomicBoolean();
        final Object doneLock = new Object();
        final boolean[] finished = { false };
        final long[] lastFrameNs = { 0L };

        clans.algorithms.fruchtermanreingold.IterationHost host = new clans.algorithms.fruchtermanreingold.IterationHost() {
            private final Object selLock = new Object();

            @Override public void onIterationStarted() {}
            @Override public void onRoundsProgress() {}
            @Override public void onRoundsLimitReached(String completionMessage) {}
            @Override public void waitUntilReadyForNextRound() {}
            @Override public void syncChangedOptionsIfNeeded() {}
            @Override public Object getSelectedSequencesLock() { return selLock; }
            @Override public boolean shouldOptimizeOnlySelectedSequences() { return false; }
            @Override public int getDetailLevel() { return 0; }

            @Override
            public void onRoundCompleted(int round, double currcool, float tmpcool, boolean nographics) {
                long now = System.nanoTime();
                if (now - lastFrameNs[0] >= 33_000_000L) {
                    lastFrameNs[0] = now;
                    latestRound.set(round);
                    if (flushScheduled.compareAndSet(false, true)) {
                        javax.swing.SwingUtilities.invokeLater(() -> {
                            try {
                                assertTrue(javax.swing.SwingUtilities.isEventDispatchThread());
                                roundField.setText("Round: " + latestRound.get());
                                java.awt.Graphics2D g = canvas.createGraphics();
                                roundField.paint(g);
                                for (int i = 0; i < data.elements; i++) {
                                    int x = (int) (Math.abs(data.positions[i][0]) % 380);
                                    int y = (int) (Math.abs(data.positions[i][1]) % 280);
                                    g.fillOval(x, y, 2, 2);
                                }
                                g.dispose();
                                paintedFrames.incrementAndGet();
                            } catch (Throwable t) {
                                edtErrors.incrementAndGet();
                            } finally {
                                flushScheduled.set(false);
                            }
                        });
                    }
                }
            }

            @Override public void onAbsoluteZeroReached() {}

            @Override
            public void onComputationFinished() {
                synchronized (doneLock) {
                    finished[0] = true;
                    doneLock.notifyAll();
                }
            }
        };

        clans.algorithms.fruchtermanreingold.IterationsComputerThread worker =
                new clans.algorithms.fruchtermanreingold.IterationsComputerThread(host, data);
        worker.start();
        synchronized (doneLock) {
            long deadline = System.currentTimeMillis() + 30_000L;
            while (!finished[0] && System.currentTimeMillis() < deadline) {
                doneLock.wait(500L);
            }
        }
        worker.join(5_000L);
        javax.swing.SwingUtilities.invokeAndWait(() -> {});

        assertTrue(finished[0], "6500 rounds should finish cleanly");
        assertEquals(6500, data.roundsCompleted);
        assertEquals(0, edtErrors.get(), "No EDT/Swing/render exceptions allowed");
        assertTrue(paintedFrames.get() < 6500, "Frame pacing should coalesce redundant repaints");
    }

    @Test
    public void gpuBatchSizeAlignsToNextSkipMultipleWhenResumingFromCpuRound() {
        assertEquals(36, clans.algorithms.fruchtermanreingold.IterationsComputerThread
                .computeAlignedGpuBatchSize(64, 100));
        assertEquals(100, clans.algorithms.fruchtermanreingold.IterationsComputerThread
                .computeAlignedGpuBatchSize(100, 100));
        assertEquals(100, clans.algorithms.fruchtermanreingold.IterationsComputerThread
                .computeAlignedGpuBatchSize(0, 100));
        assertEquals(6, clans.algorithms.fruchtermanreingold.IterationsComputerThread
                .computeAlignedGpuBatchSize(64, 10));
        assertEquals(1, clans.algorithms.fruchtermanreingold.IterationsComputerThread
                .computeAlignedGpuBatchSize(64, 1));
    }

    @Test
    public void flatLafLightAndDarkThemesInstallStyleButtonsAndIconsCleanly() throws Exception {
        final Throwable[] failure = new Throwable[1];
        javax.swing.SwingUtilities.invokeAndWait(() -> {
            try {
                clans.gui.ModernUiTheme.installOnce();
                clans.gui.ModernUiTheme.setDarkMode(false, false);
                assertTrue(clans.gui.ModernUiTheme.isFlatLafActive(),
                        "FlatLaf should be active");
                assertFalse(clans.gui.ModernUiTheme.isDarkMode(),
                        "Light mode should be active by default");
                assertEquals("com.formdev.flatlaf.themes.FlatMacLightLaf",
                        javax.swing.UIManager.getLookAndFeel().getClass().getName());

                javax.swing.JButton primary = new javax.swing.JButton("Start run");
                javax.swing.JButton secondary = new javax.swing.JButton("Initialize");
                javax.swing.JCheckBox check = new javax.swing.JCheckBox("Show names");
                javax.swing.JTextField field = new javax.swing.JTextField("0.1");
                clans.gui.ModernUiTheme.styleToolbarButton(primary, true);
                clans.gui.ModernUiTheme.styleToolbarButton(secondary, false);
                clans.gui.ModernUiTheme.styleCheckBox(check);
                clans.gui.ModernUiTheme.styleTextField(field, false);

                clans.gui.ModernUiTheme.styleRunStateButton(primary, clans.gui.ModernUiTheme.RunButtonState.START);
                assertEquals(clans.gui.ModernUiTheme.ACCENT_BLUE, primary.getBackground());
                assertEquals(java.awt.Color.WHITE, primary.getForeground());
                assertPaintedRgb(primary, 140, 32, clans.gui.ModernUiTheme.ACCENT_BLUE.getRGB());

                clans.gui.ModernUiTheme.styleRunStateButton(primary, clans.gui.ModernUiTheme.RunButtonState.STOP);
                assertEquals(clans.gui.ModernUiTheme.ACCENT_RED, primary.getBackground());
                assertEquals(java.awt.Color.WHITE, primary.getForeground());
                assertPaintedRgb(primary, 140, 32, clans.gui.ModernUiTheme.ACCENT_RED.getRGB());

                clans.gui.ModernUiTheme.styleRunStateButton(primary, clans.gui.ModernUiTheme.RunButtonState.RESUME);
                primary.setEnabled(false);
                assertPaintedRgb(primary, 140, 32, clans.gui.ModernUiTheme.getDisabledBg().getRGB());
                primary.setEnabled(true);
                assertEquals(clans.gui.ModernUiTheme.ACCENT_GREEN, primary.getBackground());
                assertEquals(java.awt.Color.WHITE, primary.getForeground());
                assertPaintedRgb(primary, 140, 32, clans.gui.ModernUiTheme.ACCENT_GREEN.getRGB());

                // Build InspectorPanel & ViewportHudPanel and switch to Dark theme live
                clans.gui.InspectorPanel inspector = new clans.gui.InspectorPanel(
                        new javax.swing.JButton("Initialize"),
                        primary,
                        new javax.swing.JToggleButton("Select"),
                        new javax.swing.JButton("Zoom selected"),
                        new javax.swing.JButton("Reset Zoom"),
                        new javax.swing.JButton("Select All"),
                        new javax.swing.JButton("Show Selected"),
                        new javax.swing.JButton("Apply"),
                        field,
                        check,
                        new javax.swing.JCheckBox("Show numbers"),
                        new javax.swing.JCheckBox("Show connections"),
                        () -> {},
                        () -> {});
                javax.swing.JPanel dummyCanvas = new javax.swing.JPanel();
                clans.gui.ViewportHudPanel hud = new clans.gui.ViewportHudPanel(dummyCanvas, () -> {});
                hud.setSize(600, 400);
                hud.doLayout();
                hud.setRoundText("Round: 42");
                assertEquals("Round: 42", hud.getRoundText());
                hud.setGpuState(true, "GPU ready");
                assertTrue(hud.isGpuState());
                for (clans.algorithms.fruchtermanreingold.LayoutEngineType eng
                        : clans.algorithms.fruchtermanreingold.LayoutEngineType.values()) {
                    hud.setLayoutEngine(eng);
                    assertEquals(eng, hud.getLayoutEngine());
                }
                assertNotNull(hud.getEnginePillComponent());

                clans.gui.ModernUiTheme.setDarkMode(true, false);
                assertTrue(clans.gui.ModernUiTheme.isDarkMode());
                assertEquals("com.formdev.flatlaf.themes.FlatMacDarkLaf",
                        javax.swing.UIManager.getLookAndFeel().getClass().getName());
                inspector.refreshTheme();

                // Verify input field, all 6 physics JSpinners, and theme toggle button are dark in Dark mode
                assertDarkColors(field.getBackground(), field.getForeground(), "thresholdField");
                java.util.List<javax.swing.JSpinner> spinners = collectComponents(inspector, javax.swing.JSpinner.class);
                assertEquals(6, spinners.size(), "Expected 6 physics JSpinners");
                for (javax.swing.JSpinner sp : spinners) {
                    javax.swing.JFormattedTextField tf = ((javax.swing.JSpinner.DefaultEditor) sp.getEditor())
                            .getTextField();
                    assertDarkColors(tf.getBackground(), tf.getForeground(), "spinner editor");
                }
                javax.swing.JButton themeToggleBtn = findButtonWithTooltip(inspector, "Switch to Light theme");
                assertNotNull(themeToggleBtn, "Theme toggle button should be present");
                String themeBtnStyle = String.valueOf(themeToggleBtn.getClientProperty("FlatLaf.style"));
                assertTrue(themeBtnStyle.contains("#232529"),
                        "Theme toggle button should blend into dark inspector (#232529): " + themeBtnStyle);
                assertPaintedRgb(themeToggleBtn, 28, 28, clans.gui.ModernUiTheme.DARK_INSPECTOR_BG.getRGB());

                // Verify all Feather-style vector icons paint cleanly
                java.awt.image.BufferedImage iconImg = new java.awt.image.BufferedImage(
                        24, 24, java.awt.image.BufferedImage.TYPE_INT_ARGB);
                java.awt.Graphics2D ig = iconImg.createGraphics();
                try {
                    for (clans.gui.StudioIcons.Kind kind : clans.gui.StudioIcons.Kind.values()) {
                        clans.gui.StudioIcons.of(kind, 16).paintIcon(inspector, ig, 2, 2);
                    }
                } finally {
                    ig.dispose();
                }

                // Restore Light theme default and check Light inputs return to bright surface + dark text
                clans.gui.ModernUiTheme.setDarkMode(false, false);
                inspector.refreshTheme();
                assertLightColors(field.getBackground(), field.getForeground(), "thresholdField (light)");
                for (javax.swing.JSpinner sp : spinners) {
                    javax.swing.JFormattedTextField tf = ((javax.swing.JSpinner.DefaultEditor) sp.getEditor())
                            .getTextField();
                    assertLightColors(tf.getBackground(), tf.getForeground(), "spinner editor (light)");
                }
                assertTrue(clans.gui.WindowAbout.buildAboutText().contains("FlatLaf"));

                java.io.File prevDir = clans.gui.NativeFileDialogs.getLastDirectory();
                java.io.File testsDir = new java.io.File("tests/data");
                if (testsDir.isDirectory()) {
                    clans.gui.NativeFileDialogs.setLastDirectory(testsDir);
                    assertEquals(testsDir.getAbsolutePath(),
                            clans.gui.NativeFileDialogs.getLastDirectory().getAbsolutePath());
                    clans.gui.NativeFileDialogs.setLastDirectory(prevDir);
                }
            } catch (Throwable t) {
                failure[0] = t;
            }
        });
        if (failure[0] != null) {
            throw new AssertionError("FlatLaf UI setup failed", failure[0]);
        }
    }

    private static void assertPaintedRgb(javax.swing.JButton button, int w, int h, int expectedRgb) {
        button.setSize(w, h);
        button.doLayout();
        java.awt.image.BufferedImage img = new java.awt.image.BufferedImage(
                w, h, java.awt.image.BufferedImage.TYPE_INT_ARGB);
        java.awt.Graphics2D g2 = img.createGraphics();
        try {
            button.paint(g2);
        } finally {
            g2.dispose();
        }
        int cornerPixel = img.getRGB(4, 4);
        assertEquals(expectedRgb, cornerPixel,
                String.format("Expected 0x%08X but painted 0x%08X", expectedRgb, cornerPixel));
    }

    private static void assertDarkColors(java.awt.Color bg, java.awt.Color fg, String label) {
        assertTrue(bg.getRed() < 80 && bg.getGreen() < 80 && bg.getBlue() < 80,
                label + " bg should be dark, got " + bg);
        assertTrue(fg.getRed() > 180 && fg.getGreen() > 180 && fg.getBlue() > 180,
                label + " fg should be light, got " + fg);
    }

    private static void assertLightColors(java.awt.Color bg, java.awt.Color fg, String label) {
        assertTrue(bg.getRed() > 240 && bg.getGreen() > 240 && bg.getBlue() > 240,
                label + " bg should be light, got " + bg);
        assertTrue(fg.getRed() < 60 && fg.getGreen() < 60 && fg.getBlue() < 60,
                label + " fg should be dark, got " + fg);
    }

    private static <T extends java.awt.Component> java.util.List<T> collectComponents(
            java.awt.Container root, Class<T> type) {
        java.util.List<T> found = new java.util.ArrayList<>();
        for (java.awt.Component c : root.getComponents()) {
            if (type.isInstance(c)) {
                found.add(type.cast(c));
            }
            if (c instanceof java.awt.Container) {
                found.addAll(collectComponents((java.awt.Container) c, type));
            }
        }
        return found;
    }

    private static javax.swing.JButton findButtonWithTooltip(java.awt.Container root, String tooltip) {
        for (javax.swing.JButton b : collectComponents(root, javax.swing.JButton.class)) {
            if (tooltip.equals(b.getToolTipText())) {
                return b;
            }
        }
        return null;
    }

    @Test
    public void defaultMaxMoveIsConservativeZeroPointZeroOne() {
        ClusterData fresh = new ClusterData(
                new clans.model.proteins.MinimalHsp[0],
                new clans.model.proteins.AminoAcidSequence[0],
                new String[0],
                new java.util.HashMap<String, Integer>(),
                10.0, 0.1, -1f, 0, 1, false, "", "blastp ", true,
                "makeblastdb -dbtype prot", new String[0], new StringBuffer(), null);
        assertEquals(0.01f, fresh.maxmove, 1e-7f);
        clans.io.ClusterDataLoadHelper helper = new clans.io.ClusterDataLoadHelper();
        assertEquals(0.01f, helper.maxmove, 1e-7f);
    }

    @Test
    public void layoutEngineCliParsingAndHelpText() {
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.FRUCHTERMAN_REINGOLD,
                clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("fr"));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.FORCE_ATLAS_2,
                clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("fa2"));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.GRAPH_UMAP,
                clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("umap"));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.GRAPH_TSNE,
                clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("t-sne"));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.GRAPH_ANCHORMAP,
                clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("anchormap"));
        assertNull(clans.algorithms.fruchtermanreingold.LayoutEngineType.parseCliName("unknown_engine"));

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-layout", "umap" }));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.GRAPH_UMAP, Main.layoutEngine);

        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-layout", "anchormap" }));
        assertEquals(clans.algorithms.fruchtermanreingold.LayoutEngineType.GRAPH_ANCHORMAP, Main.layoutEngine);

        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-layout", "does_not_exist" }));

        assertTrue(Main.buildUsageHelpText().contains("-layout"));
    }
}
