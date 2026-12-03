package clans.gui;

public class WindowAbout extends javax.swing.JDialog {

	/**
	 * 
	 */
	private static final long serialVersionUID = -7085934144448877843L;

	public static final String LAST_MODIFIED_DATE = "2026-11-13";

	private javax.swing.JButton closeButton;
	private javax.swing.JPanel footerPanel;
	private javax.swing.JScrollPane scrollPane;
	private javax.swing.JTextArea textarea;
	private javax.swing.JTextField topfield;

	public WindowAbout(java.awt.Frame parent, boolean modal) {
		super(parent, modal);
		ModernUiTheme.installOnce();
		initComponents();
	}

	private void initComponents() {
		setTitle("About CLANS");
		setDefaultCloseOperation(javax.swing.WindowConstants.DISPOSE_ON_CLOSE);

		topfield = new javax.swing.JTextField();
		topfield.setText("CLANS — Cluster Analysis of Sequences (Modified " + LAST_MODIFIED_DATE + ")");
		ModernUiTheme.styleDialogHeader(topfield);
		getContentPane().add(topfield, java.awt.BorderLayout.NORTH);

		textarea = new javax.swing.JTextArea();
		textarea.setText(buildAboutText());
		scrollPane = new javax.swing.JScrollPane(textarea);
		ModernUiTheme.styleDialogTextArea(textarea, scrollPane, 660, 440);
		textarea.setCaretPosition(0);
		getContentPane().add(scrollPane, java.awt.BorderLayout.CENTER);

		closeButton = new javax.swing.JButton("Close");
		closeButton.addActionListener(evt -> {
			setVisible(false);
			dispose();
		});
		footerPanel = new javax.swing.JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.RIGHT, 0, 0));
		ModernUiTheme.styleFooterPanel(footerPanel, closeButton);
		footerPanel.add(closeButton);
		getContentPane().add(footerPanel, java.awt.BorderLayout.SOUTH);

		pack();
		setLocationRelativeTo(getParent());
	}

	public static String buildAboutText() {
		return "CLANS (Cluster Analysis of Sequences)\n"
				+ "Last code modification: " + LAST_MODIFIED_DATE + "\n"
				+ "\n"
				+ "ORIGINAL AUTHORS & BACKGROUND\n"
				+ "CLANS was originally developed by Tancred Frickey at the Max-Planck-Institute for Developmental Biology "
				+ "in Tuebingen, Germany (2004-2014), with extensions for microarray expression analysis, functional annotation "
				+ "overlays, and automated cluster detection.\n"
				+ "\n"
				+ "MAJOR CHANGES COMPARED TO THE ORIGINAL CLANS CODEBASE\n"
				+ "1. Build & Runtime Modernization:\n"
				+ "   - Migrated to Java 21 and a reproducible Maven build producing an executable fat-JAR (clans.jar).\n"
				+ "   - Added an automated JUnit 5 regression and performance benchmark suite verifying numerical parity.\n"
				+ "\n"
				+ "2. Fruchterman-Reingold Engine Refactoring & Optimization:\n"
				+ "   - Decoupled the layout engine from the Swing GUI (pure headless computation engine).\n"
				+ "   - Flattened graph positions, movements, and edge weights into primitive Structure-of-Arrays (SoA) "
				+ "and Compressed Sparse Row (CSR) adjacency structures with zero per-iteration heap allocations.\n"
				+ "   - Replaced per-round thread creation with a persistent worker thread pool and hybrid spin-park barrier.\n"
				+ "   - Added algebraic fast paths for default repulsion/attraction exponents (pow=1) and SIMD-friendly loops.\n"
				+ "   - Buffered file I/O for faster loading and saving of .clans datasets.\n"
				+ "\n"
				+ "3. Corrected Momentum Handling Enabled by Default:\n"
				+ "   - Fixed previous-round movement vector carryover (-fixmomentum T is now the default).\n"
				+ "   - Legacy zeroed-momentum behavior remains available when explicitly passing -fixmomentum F.\n"
				+ "\n"
				+ "4. Modernized BLAST+ Execution & Multi-Threaded Sequence Addition:\n"
				+ "   - Defaults to BLAST+ (blastp + makeblastdb -dbtype prot) with multi-threading via -num_threads "
				+ "and -mt_mode 1 (split by queries, configurable via -mt_mode).\n"
				+ "   - Added -blastpgp flag to switch back to legacy blastpgp and formatdb when required.\n"
				+ "   - Isolated BLAST intermediate cache files per input dataset (tmpblasthsp_<basename>.txt, overridable "
				+ "via -tmpblasthsp) with session-scoped temporary files and proper cache reset on -readblast F.\n"
				+ "   - Fixed multi-threaded sequence addition (-olddata + -newseqs with -cpu > 1) and added headless -saveto.\n"
				+ "\n"
				+ "5. User Interface & Documentation:\n"
				+ "   - Modernized Swing UI using FlatLaf 3.8 (Light default with live Dark theme toggle, right-hand\n"
				+ "     Studio Inspector, and floating Round & clickable CPU/GPU HUD pills over the 2D/3D viewport)\n"
				+ "     plus hardened EDT frame pacing for remote X11 sessions.\n"
				+ "   - Added -help CLI summary and complete build/CLI documentation in README.md and CLI_OPTIONS.md.\n"
				+ "\n"
				+ "6. Optional CUDA GPU Acceleration:\n"
				+ "   - Added JNI/CUDA Fruchterman-Reingold backend (-gpu T) keeping SoA/CSR state resident in VRAM across rounds.\n"
				+ "   - Bundles libclans_cuda.so in clans.jar and falls back safely to the multi-threaded CPU engine when no GPU is present.\n";
	}

}
