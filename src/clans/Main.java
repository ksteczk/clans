package clans;

import java.io.*;
import java.text.ParseException;
import java.util.*;

import clans.algorithms.EnrichWithSimilarSequences;
import clans.algorithms.ClusterDetection;
import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine;
import clans.algorithms.fruchtermanreingold.LayoutEngineType;
import clans.gui.ProgramWindow;
import clans.headless.ClusteringWithoutGui;
import clans.io.AlignmentHandling;
import clans.io.BitscoreAndDescriptionIO;
import clans.io.BlastTempFiles;
import clans.io.BlastVersion2;
import clans.io.ClusterDataLoadHelper;
import clans.model.ClusterData;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalHsp;
import clans.model.SequenceCluster;
import clans.model.SequenceGroup;

public class Main {

	public static final String APP_VERSION = "0.2.0";

	public static void main(String[] args) {
		configureRemoteX11Defaults();

		if (args.length == 0) {
			docalc = false;

		} else if (args.length == 1) {
			if (args[0].length() > 0 && !args[0].equals("?") && args[0].charAt(0) != '-') {
				input_filename = args[0];
				docalc = false;
				args = new String[0];
			}
		}
		String[] inargs = args;

		// check if a config file is set
		if (!get_configuration_file_argument(args)) {
			System.err.println("unable to check args.");
			return;
		}

		// read configuration file if it exists
		File testfile = new File(conffilename);
		if (testfile.exists()) {
			if (!parse_configuration_file(conffilename)) {
				System.err.println("unable to read conffile " + conffilename + "; using defaults");
			}
		} else {
			System.err.println("Warning: " + conffilename
					+ " does not exists, will be using default and command-line options only");
		}

		if (!parse_arguments(inargs)) {
			System.err.println("unable to read args; exiting program.");
			print_usage_help();
			return;
		}

		resolveDerivedDefaults();

		FruchtermanReingoldEngine.fixMomentumCopy = fixMomentum;
		FruchtermanReingoldEngine.useGpuDefault = useGpu;
		FruchtermanReingoldEngine.layoutEngineDefault = layoutEngine;

		if (!start_computations()) {
			System.err.println("Error in start_computations().");
		}
		return;
	}

	/**
	 * Detects SSH/remote X11 sessions on Unix/Linux (e.g. X11 forwarding to VcXsrv on Windows).
	 */
	public static boolean isRemoteX11Session() {
		return isRemoteX11Session(
				System.getProperty("os.name", ""),
				System.getenv("SSH_CONNECTION"),
				System.getenv("SSH_CLIENT"),
				System.getenv("DISPLAY"));
	}

	static boolean isRemoteX11Session(String osName, String sshConn, String sshClient, String display) {
		String os = (osName == null ? "" : osName).toLowerCase(Locale.ROOT);
		if (os.contains("win") || os.contains("mac")) {
			return false;
		}
		if ((sshConn != null && !sshConn.isEmpty()) || (sshClient != null && !sshClient.isEmpty())) {
			return display != null && !display.isEmpty();
		}
		return display != null && !display.isEmpty() && !display.startsWith(":");
	}

	/**
	 * Configures safe Java2D defaults before AWT/Swing initialization on remote X11 sessions
	 * so forwarded X servers (such as VcXsrv) are not overwhelmed by XRender/Pixmap traffic.
	 */
	static void configureRemoteX11Defaults() {
		if (!isRemoteX11Session()) {
			return;
		}
		if (System.getProperty("sun.java2d.xrender") == null) {
			System.setProperty("sun.java2d.xrender", "false");
		}
		if (System.getProperty("sun.java2d.pmoffscreen") == null) {
			System.setProperty("sun.java2d.pmoffscreen", "false");
		}
	}

	static StringBuffer errbuff = new StringBuffer();

	static String conffilename = "clans.conf"; // file name of the config file
	static String infilename = "stdin"; // default input
	static String cmd = "";// command to prepend to anything the system executes (i.e. nice -19)

	static String blastpath = "blastp ";// command necessary to start blast (if path location is needed don't forget it)
	static boolean blastpathExplicit = false;
	static int blastblocks = 50;// the number of sequences to do at the same time in one blast
	static boolean addblastvbparam = true;// check to see whether I have more sequences than blast would normally return
											// hits for
	static String formatdbpath = "makeblastdb -dbtype prot";// command needed to execute formatdb/makeblastdb
	static boolean formatdbpathExplicit = false;
	static boolean useLegacyBlast = false;
	static int mtMode = 1;// default BLAST+ -mt_mode (1 = split by queries)
	static String[] referencedb = new String[0];// holds the databases to blast against to generate psiblast profiles

	static boolean skipcheckdone = true; // check for a DONE in tmpblasthsp and then skip all further checks (if false)
	static double eval = 10;// default maximum evalue to accept for hsp
	static double pval = 0.1;// default maximum pvalue to accept for hsp
	static float coverage = (float) 0;// necessary minimal coverage for blast hsp
	static float scval = (float) -1;// necessary minimal blast score/collumn for blast hsp
	static float ident = (float) 0;// necessary minimal identity to query for blast hsp
	static float minconf = 6;// what is the minimal confidence value to take as significant
	static int verbose = 1;// verbose mode
	static int cpu = 1; // how many cpu's should I use
	static boolean useallrounds = false;// do you want to use all or oly the last psiblast round for computing
										// confidences?
	static String saveblastname = "tmpblasthsp.txt";// name of blast cache file (auto-derived from input if not explicit)
	static boolean saveblastnameExplicit = false;
	static boolean readblast = true;// do I want to read blasts from a savefile?
	static boolean lowmem = false;// do I want to temporarily save results to hdd?
	static boolean save_intermediate_results = false;// do I want to save my sequence positions in 3d?
	static boolean docalc = true;// do I want to do calculations or just open a clustertest window?
	static boolean nographics = false;// do I want to NOT start the graphical interface?
	static boolean fixMomentum = true;// default: carry previous-round momentum vectors properly; -fixmomentum F restores legacy behavior
	static boolean useGpu = false;// optional CUDA GPU acceleration (-gpu T)
	static LayoutEngineType layoutEngine = LayoutEngineType.FRUCHTERMAN_REINGOLD;// layout model (-layout fr|fa2|umap|tsne|anchormap)
	static String savetoname = null;// define a savefile to save results to (only if used in conjunction with -dorounds
									// and -load)
	static boolean initialize = false; // if true will initialize the clustermap upon loading
	static int dorounds = -1; // how many rounds to cluster by (only if used in conjunction with -load)
	static boolean clusterConvex = false; // Do convex clustering and add the clusters to the output file (only if used in conjunction with -load, -savetoname, and dorounds >= 0)
	static int minClusterSeqNum = 2; // Minimum number of sequences in a cluster (only with -load, -savetoname, dorounds >= 0, and clusterConvex)
	static float stdevCutoff = 0.5f; // Standard deviation cutoff for convex clustering (only with -load, -savetoname, dorounds >= 0, and clusterConvex)

	// variables used for adding new sequences to an already present dataset
	static String olddata = "";
	static String newseqs = "";
	static String input_filename = null;
	static String bitscoresFilename = null;
	static double maxBitscore = -1.0;
	static double thresholdBitscore = -1.0;
	static String descriptionsFilename = null;
	static boolean enrichseqs = false;
	static double gatherseqseval = 1e-10;
	static double rmseqseval = 1e-25;
	static int maxenrichseqsnum = -1;
	static int exhaustive = 1;// if I add new sequences do the fast version and only look for one way blast hits!

	static void resetDefaults() {
		errbuff = new StringBuffer();
		conffilename = "clans.conf";
		infilename = "stdin";
		cmd = "";
		blastpath = "blastp ";
		blastpathExplicit = false;
		blastblocks = 50;
		addblastvbparam = true;
		formatdbpath = "makeblastdb -dbtype prot";
		formatdbpathExplicit = false;
		useLegacyBlast = false;
		mtMode = 1;
		referencedb = new String[0];
		skipcheckdone = true;
		eval = 10;
		pval = 0.1;
		coverage = 0f;
		scval = -1f;
		ident = 0f;
		minconf = 6f;
		verbose = 1;
		cpu = 1;
		useallrounds = false;
		saveblastname = "tmpblasthsp.txt";
		saveblastnameExplicit = false;
		readblast = true;
		lowmem = false;
		save_intermediate_results = false;
		docalc = true;
		nographics = false;
		fixMomentum = true;
		useGpu = false;
		layoutEngine = LayoutEngineType.FRUCHTERMAN_REINGOLD;
		savetoname = null;
		initialize = false;
		dorounds = -1;
		clusterConvex = false;
		minClusterSeqNum = 2;
		stdevCutoff = 0.5f;
		olddata = "";
		newseqs = "";
		input_filename = null;
		bitscoresFilename = null;
		maxBitscore = -1.0;
		thresholdBitscore = -1.0;
		descriptionsFilename = null;
		enrichseqs = false;
		gatherseqseval = 1e-10;
		rmseqseval = 1e-25;
		maxenrichseqsnum = -1;
		exhaustive = 1;
	}

	static void resolveDerivedDefaults() {
		if (cpu < 1) {
			cpu = 1;
		}
		if (useLegacyBlast) {
			if (!blastpathExplicit) {
				blastpath = "blastpgp";
			}
			if (!formatdbpathExplicit) {
				formatdbpath = "formatdb -p T";
			}
		} else {
			if (!blastpathExplicit) {
				blastpath = "blastp ";
			}
			if (!formatdbpathExplicit) {
				formatdbpath = "makeblastdb -dbtype prot";
			}
		}
		if (!saveblastnameExplicit) {
			saveblastname = BlastTempFiles.defaultSaveBlastName(infilename, olddata, newseqs);
		}
	}

	static String buildUsageHelpText() {
		StringBuilder sb = new StringBuilder();
		sb.append("CLANS v").append(APP_VERSION).append("\n");
		sb.append("USAGE: java -jar clans.jar [options]\n");
		sb.append("For large datasets: java -Xmx4g -jar clans.jar [options]\n");
		sb.append("See CLI_OPTIONS.md for full option reference and build instructions.\n");
		sb.append("-------------------OPTIONS--------------------\n");
		sb.append("-help | --help | -?   Print this summary of available options\n");
		sb.append("-conf | -c <file>     Configuration file (def: clans.conf)\n");
		sb.append("-infile | -i <file>   Input FASTA sequence file (def: stdin)\n");
		sb.append("-infile_bitscores <f> Tab-delimited id1<TAB>id2<TAB>score -> synthetic E-values (alias: -bitscores)\n");
		sb.append("-max_score <double>   Upper score cap for -infile_bitscores (above capped at max; def: unset)\n");
		sb.append("-threshold_score <d>  Score mapped to E=0.001; below scales linearly 0.001..0.1 (def: unset)\n");
		sb.append("-import_descriptions  Tab-delimited id<TAB>description metadata (aliases: -descriptions, -desc)\n");
		sb.append("-load | -l <file>     Load existing .clans file (skips BLAST)\n");
		sb.append("-rounds <int>         Clustering rounds in headless mode (def: ").append(dorounds).append(")\n");
		sb.append("-saveto <file>        Save .clans results (headless -infile, -load/-rounds, or -newseqs)\n");
		sb.append("-initialize t/F       Randomly initialize positions in headless mode (def: ").append(initialize).append(")\n");
		sb.append("-nographics t/F       Headless mode without GUI (def: ").append(nographics).append(")\n");
		sb.append("-docalc T/f           Run BLAST/GUI calculation or open GUI directly (def: ").append(docalc).append(")\n");
		sb.append("-cpu <int>            Number of threads / CPUs to use (def: ").append(cpu).append(")\n");
		sb.append("-gpu [t/F]            Use optional CUDA GPU acceleration with CPU fallback (def: F)\n");
		sb.append("-fixmomentum T/f      Carry over previous-round momentum (def: T; use F for legacy bug)\n");
		sb.append("-layout <engine>      Layout model: fr, fa2, umap, tsne, anchormap (def: fr)\n");
		sb.append("-blastpgp [t/F]       Use legacy blastpgp + formatdb instead of BLAST+ blastp/makeblastdb (def: F)\n");
		sb.append("-mt_mode <0|1|2>      BLAST+ multi-thread mode: 0=auto, 1=queries, 2=db (def: ").append(mtMode).append(")\n");
		sb.append("-blastpath \"<cmd>\"    BLAST executable + custom args (def: ").append(blastpath.trim()).append(")\n");
		sb.append("-formatdbpath \"<cmd>\" Database formatter + args (def: ").append(formatdbpath).append(")\n");
		sb.append("-blastblocks <int>    Queries per BLAST invocation block (def: ").append(blastblocks).append(")\n");
		sb.append("-addblastvb T/f       Auto-set -num_descriptions/-num_alignments (-v/-b) when N>250 (def: T)\n");
		sb.append("-tmpblasthsp <file>   BLAST intermediate cache file (def: tmpblasthsp_<basename>.txt)\n");
		sb.append("-readblast T/f        Resume/read cached BLAST results from tmpblasthsp file (def: T)\n");
		sb.append("-eval <double>        Maximum BLAST E-value (def: ").append(eval).append(")\n");
		sb.append("-pval <double>        Maximum P-value cutoff for HSPs (def: ").append(pval).append(")\n");
		sb.append("-scval <float>        Score/query_length cutoff if >=0 (def: ").append(scval).append(")\n");
		sb.append("-referencedb \"<dbs>\"  Reference databases for PSI-BLAST profiles\n");
		sb.append("-cmd \"<prefix>\"       Command prefix prepended to external processes (e.g. nice)\n");
		sb.append("-savepos t/F          Save intermediate coordinates per round to .savepos (def: F)\n");
		sb.append("-clusterConvex t/F    Run convex clustering when saving headless (def: F)\n");
		sb.append("-minClusterSeqNum <n> Minimum sequences per convex cluster (def: ").append(minClusterSeqNum).append(")\n");
		sb.append("-stdevCutoff <float>  Std-dev cutoff for convex clustering (def: ").append(stdevCutoff).append(")\n");
		sb.append("-olddata <file>       Existing .clans file to add sequences to\n");
		sb.append("-newseqs <file>       FASTA file with new sequences to add (requires -olddata)\n");
		sb.append("-exhaustive <0|1|2>   Add-seq BLAST mode: 0=one-way, 1=backvalidation, 2=full rerun (def: ").append(exhaustive).append(")\n");
		sb.append("-enrichseqs t/F       Enrich -newseqs via -referencedb before adding (def: F)\n");
		sb.append("-gatherseqseval <d>   E-value threshold for sequence enrichment (def: ").append(gatherseqseval).append(")\n");
		sb.append("-rmseqseval <double>  Similarity filter E-value in enrichment (def: ").append(rmseqseval).append(")\n");
		sb.append("-maxenrichseqsnum <n> Max enriched sequences per query (def: ").append(maxenrichseqsnum).append(")\n");
		sb.append("-lowmem t/F           Use lower-memory temp handling where supported (def: F)\n");
		sb.append("-skipcheckdone T/f    Legacy DONE-line check flag (def: T)\n");
		sb.append("-verbose <int>        Verbosity level (def: ").append(verbose).append(")\n");
		sb.append("----------------------------------------------");
		return sb.toString();
	}

	static void print_usage_help() {
		System.out.println(buildUsageHelpText());
	}

	static void print_settings() {
		System.out.println("------------------SETTINGS-------------------");
		System.out.println("conffile=" + conffilename);
		System.out.println("infilename=" + infilename);
		System.out.println("loadname=" + input_filename);
		if (bitscoresFilename != null) {
			System.out.println("bitscoresFile=" + bitscoresFilename);
		}
		if (maxBitscore > 0.0) {
			System.out.println("max_score=" + maxBitscore);
		}
		if (thresholdBitscore > 0.0) {
			System.out.println("threshold_score=" + thresholdBitscore);
		}
		if (descriptionsFilename != null) {
			System.out.println("descriptionsFile=" + descriptionsFilename);
		}

		if (input_filename != null && dorounds >= 0) {
			System.out.println("rounds=" + dorounds);
			System.out.println("saveto=" + savetoname);
			System.out.println("clusterConvex=" + clusterConvex);

			if(clusterConvex) {
				System.out.println("minClusterSeqNum=" + minClusterSeqNum);
				System.out.println("stdevCutoff=" + stdevCutoff);
			}
		}

		System.out.println("cmd=" + cmd);

		System.out.println("blastpgp=" + useLegacyBlast);
		System.out.println("blastpath=" + blastpath);
		System.out.println("mt_mode=" + mtMode);
		System.out.println("blastblocks=" + blastblocks);
		System.out.println("addblastvb=" + addblastvbparam);
		System.out.println("formatdbpath=" + formatdbpath);
		System.out.println("tmpblasthsp=" + saveblastname);

		System.out.print("referencedb: ");
		for (int i = 0; i < referencedb.length; i++) {
			System.out.print(referencedb[i] + "; ");
		}

		System.out.println();
		System.out.println("skipcheckdone=" + skipcheckdone);
		System.out.println("eval=" + String.valueOf(eval));
		System.out.println("pval=" + String.valueOf(pval));
		System.out.println("scval=" + String.valueOf(scval));
		System.out.println("verbose=" + String.valueOf(verbose));
		System.out.println("cpu=" + String.valueOf(cpu));
		System.out.println("lowmem=" + lowmem);

		System.out.println("savepos=" + save_intermediate_results);
		System.out.println("docalc=" + docalc);

		System.out.println("nographics=" + nographics);

		System.out.println("readblast=" + readblast);
		System.out.println("olddata=" + olddata);
		System.out.println("newseqs=" + newseqs);
		System.out.println("enrichseqs=" + enrichseqs);
		if (enrichseqs) {
			System.out.println("gatherseqseval=" + gatherseqseval);
			System.out.println("rmseqseval=" + rmseqseval);
			System.out.println("maxenrichseqsnum=" + maxenrichseqsnum);
		}

		System.out.println("exhaustive=" + exhaustive + "; 0=one way search; 1=backvalidation; 2=redo all blast runs");
		System.out.println("fixmomentum=" + fixMomentum);
		System.out.println("gpu=" + useGpu);
		System.out.println("layout=" + layoutEngine.getShortLabel());
		System.out.println("--------------END OF SETTINGS----------------\n");
	}

	/**
	 * coordinates data preparation and starts the GUI
	 * 
	 * @return true if successful
	 */
	static boolean start_computations() {
		if (verbose > 0) {
			print_settings();
		}

		Map<String, String> cliDescriptions = null;
		if (descriptionsFilename != null) {
			try {
				cliDescriptions = BitscoreAndDescriptionIO.loadDescriptions(new File(descriptionsFilename));
			} catch (IOException e) {
				System.err.println(
						"ERROR reading descriptions file '" + descriptionsFilename + "': " + e.getMessage());
				return false;
			}
		}

		if (docalc) {

			if (olddata.length() == 0) {
				AminoAcidSequence[] sequences;
				HashMap<String, Integer> sequence_name_internal_mapping;
				String[] sequence_names;
				MinimalHsp[] blasthits;

				if (bitscoresFilename != null) {
					BitscoreAndDescriptionIO.BitscoreImportResult bitscoreResult;
					try {
						bitscoreResult = BitscoreAndDescriptionIO.loadBitscores(
								new File(bitscoresFilename), eval, maxBitscore, thresholdBitscore);
					} catch (IOException | ParseException | IllegalArgumentException e) {
						System.err.println(
								"ERROR reading bitscores file '" + bitscoresFilename + "': " + e.getMessage());
						return false;
					}
					sequences = bitscoreResult.sequences;
					sequence_names = bitscoreResult.sequenceNames;
					sequence_name_internal_mapping = bitscoreResult.nameMapping;
					blasthits = bitscoreResult.blasthits;
					if (sequences.length <= 1) {
						System.err.println("One or less entries read, nothing to do.");
						return true;
					}
					String conversionMode;
					if (thresholdBitscore > 0.0) {
						conversionMode = String.format(Locale.US,
								"threshold-anchored (<=%.4g linear 0.1->0.001; >%.4g log10->1e-300 at max=%.4g)",
								thresholdBitscore, thresholdBitscore, bitscoreResult.maxScore);
					} else if (bitscoreResult.usedScaledMapping) {
						conversionMode = String.format(Locale.US, "log10-scaled (10^(-300*score/%.4g))",
								bitscoreResult.maxScore);
					} else {
						conversionMode = "Karlin-Altschul base-2 (2^-score)";
					}
					System.out.println("Loaded " + sequences.length + " entries and " + blasthits.length
							+ " directed pairs from '" + bitscoresFilename + "' (max score=" + bitscoreResult.maxScore
							+ ", mapping=" + conversionMode + ", min synthetic E="
							+ String.format(Locale.US, "%.3e", bitscoreResult.minSyntheticEvalue) + ", eval cutoff="
							+ eval + ").");
				} else {
					// generate similarities by running BLAST on the input fasta file
					sequences = AlignmentHandling.parse_fasta_format(infilename);

					if (verbose > 3) {
						System.out.println("sequences read:");
						for (int i = 0; i < sequences.length; i++) {
							System.out.println(i + " " + sequences[i].name);
							System.out.println(i + " " + sequences[i].seq);
						}
					}

					if (sequences.length <= 1) {
						System.err.println("One or less sequences read, nothing to do.");
						return true;
					}

					// now set up a vector array that will hold the blast hsp's
					sequence_name_internal_mapping = new HashMap<String, Integer>(
							(int) (sequences.length / 0.84), (float) 0.85);// mapping of names to array indices
					sequence_names = new String[sequences.length];
					for (int i = 0; i < sequences.length; i++) {
						sequence_names[i] = sequences[i].name;
						sequences[i].name = new String("sequence" + i); // assign internally used names
						sequence_name_internal_mapping.put(sequences[i].name, new Integer(i));
						sequences[i].seq = sequences[i].seq.toUpperCase();
					}

					// run blast
					boolean isblastplus = !BlastTempFiles.isLegacyBlastCommand(blastpath);
					BlastVersion2 mysearchblast = new BlastVersion2(errbuff, addblastvbparam, isblastplus, cpu,
							blastblocks, cmd, blastpath, formatdbpath, eval, pval, coverage, scval, ident, verbose,
							saveblastname, readblast, sequence_name_internal_mapping, mtMode);
					blasthits = mysearchblast.gethits(sequences);
					mysearchblast = null;
				}

				int sequence_number = sequences.length;
				applyCliDescriptionsIfPresent(sequence_names, cliDescriptions);

				// start the GUI or export headlessly
				if (nographics == false) {
					System.out.println("...reading data");
					
					ClusterData myclusterdata = new ClusterData(blasthits, sequences, sequence_names,
							sequence_name_internal_mapping, eval, pval, scval, verbose, cpu, save_intermediate_results,
							cmd, blastpath, addblastvbparam, formatdbpath, referencedb, errbuff, input_filename);
					
					myclusterdata.setRoundsLimit(dorounds);// set the limit of how often to run this
					
					ProgramWindow myclusterer = new ProgramWindow(myclusterdata);
					myclusterer.setVisible(true);

				} else if (savetoname != null) {
					float[][] initPos = new float[sequence_number][ClusterData.dimensions];
					java.util.Random rand = new java.util.Random(System.currentTimeMillis());
					for (int i = 0; i < sequence_number; i++) {
						for (int d = 0; d < ClusterData.dimensions; d++) {
							initPos[i][d] = rand.nextFloat();
						}
					}
					if (!saveHeadlessDataset(blasthits, ClusterMethods.removeGapsFromSequences(sequences),
							sequence_names, sequence_name_internal_mapping, initPos, 0.01f, pval, null, null,
							bitscoresFilename != null ? "done preparing bitscore dataset"
									: "done clustering input sequences")) {
						return false;
					}
				} else {
					System.out.println("DONE. To visualize results restart program with the -nographics F option.");
				}

			} else if (newseqs.length() > 0) { // load data from olddata and add data from newseqs
				System.out.println("reading old data");
				
				
				ClusterDataLoadHelper readdata;
				try {
					readdata = ClusterData.load_run_from_file(new java.io.File(olddata));
					
				} catch (FileNotFoundException e) {
					System.err.println("file not found: " + olddata);
					return false;
					
				} catch (ParseException e) {
					System.err.println("line " + e.getErrorOffset() + ": " + e.getMessage());
					return false;
					
				} catch (IOException e) {
					System.err.println(e.getMessage());
					return false;
				}

				System.out.println("reading new sequences");
				AminoAcidSequence[] newaln = AlignmentHandling.read(newseqs);

				if (enrichseqs) {
					if (referencedb.length == 0) {
						System.err.println("ERROR, no referencedb specified, unable to enrich dataset, skipping.");
					} else {
						System.out.println("starting sequences=" + newaln.length);
						newaln = new EnrichWithSimilarSequences().enrich(newaln, cmd, blastpath, formatdbpath, referencedb, cpu,
								gatherseqseval, rmseqseval, maxenrichseqsnum);
						System.out.println("enriched sequences=" + newaln.length);
					}
				}

				// now copy the position of the points and assign random positions to the new sequences
				int newelements = newaln.length;
				int readelements = readdata.inaln.length;
				int allelements = newelements + readelements;

				String[] sequence_names = new String[allelements];
				AminoAcidSequence[] sequences = new AminoAcidSequence[allelements];
				HashMap<String, Integer> sequence_name_internal_mapping = new HashMap<String, Integer>();

				float[][] allposarr = new float[allelements][3];
				for (int i = 0; i < readelements; i++) {
					sequence_names[i] = readdata.inaln[i].name;
					readdata.inaln[i].name = new String("sequence" + i);
					sequence_name_internal_mapping.put(readdata.inaln[i].name, new Integer(i));
					sequences[i] = readdata.inaln[i];
					allposarr[i][0] = readdata.posarr[i][0];
					allposarr[i][1] = readdata.posarr[i][1];
					allposarr[i][2] = readdata.posarr[i][2];
				}

				java.util.Random rand = new java.util.Random(System.currentTimeMillis());
				int[] newnumarr = new int[newelements];
				for (int i = 0; i < newelements; i++) {
					sequence_names[readelements + i] = newaln[i].name;
					newaln[i].name = new String("sequence" + (readelements + i));
					sequence_name_internal_mapping.put(newaln[i].name, new Integer(readelements + i));
					newnumarr[i] = readelements + i;
					sequences[readelements + i] = newaln[i];
					allposarr[readelements + i][0] = rand.nextFloat();
					allposarr[readelements + i][1] = rand.nextFloat();
					allposarr[readelements + i][2] = rand.nextFloat();
				}

				// run BLAST (multi-thread safe BLAST+/legacy pipeline)
				boolean isblastplus = !BlastTempFiles.isLegacyBlastCommand(blastpath);
				BlastVersion2 mysearchblast = new BlastVersion2(errbuff, addblastvbparam, isblastplus, cpu,
						blastblocks, cmd, blastpath, formatdbpath, eval, pval, coverage, scval, ident, verbose,
						saveblastname, readblast, sequence_name_internal_mapping, mtMode);
				double mypval = readdata.pval;
				float mymaxmove = readdata.maxmove;
				java.awt.Color[] oldColorArr = readdata.colorarr;
				float[] oldColorCutoffs = readdata.colorcutoffs;
				MinimalHsp[] blasthits = mysearchblast.gethitsForAddedSequences(readdata.inaln, readdata.blasthits,
						newaln, exhaustive);

				newaln = null;
				readdata = null;
				applyCliDescriptionsIfPresent(sequence_names, cliDescriptions);

				if (nographics == false) { // start the GUI
					System.out.println("...reading data");
					ClusterData myclusterdata = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0],
							new String[0], new HashMap<String, Integer>(), eval, pval, scval, verbose, cpu,
							save_intermediate_results, cmd, blastpath, addblastvbparam, formatdbpath, referencedb,
							errbuff, input_filename);
					
					myclusterdata.setRoundsLimit(dorounds); // set the limit of how often to run this
					
					ProgramWindow myclusterer = new ProgramWindow(myclusterdata);
					
					myclusterer.initaddedseqs(blasthits, sequences, sequence_names, sequence_name_internal_mapping,
							newnumarr, allposarr, mymaxmove, mypval, true);
					readdata = null;
					
					myclusterer.setVisible(true);
				} else if (savetoname != null) {
					if (!saveHeadlessDataset(blasthits, sequences, sequence_names, sequence_name_internal_mapping,
							allposarr, mymaxmove, mypval, oldColorArr, oldColorCutoffs,
							"done adding sequences")) {
						return false;
					}
				} else {
					System.out.println("DONE. To visualize results restart with -nographics F or specify -saveto <file>.");
				}

			} else { // load data from olddata
				System.out.println("Reading old data from " + olddata);
				ClusterDataLoadHelper readdata;
				
				try {
					readdata = ClusterData.load_run_from_file(new java.io.File(olddata));
				} catch (FileNotFoundException e) {
					System.err.println("file not found: " + olddata);
					return false;
					
				} catch (ParseException e) {
					System.err.println("line " + e.getErrorOffset() + ": " + e.getMessage());
					return false;
					
				} catch (IOException e) {
					System.err.println(e.getMessage());
					return false;
				}
				
				int seqnum = readdata.inaln.length;
				HashMap<String, Integer> sequence_name_internal_mapping = new HashMap<String, Integer>(
						(int) (seqnum / 0.74), (float) 0.75); // mapping of names to array indices
				String[] sequence_names = new String[seqnum];

				for (int i = 0; i < seqnum; i++) {
					sequence_names[i] = readdata.inaln[i].name;
					readdata.inaln[i].name = new String("sequence" + i);// assign internally used names
					sequence_name_internal_mapping.put(readdata.inaln[i].name, new Integer(i));
					readdata.inaln[i].seq = readdata.inaln[i].seq.toUpperCase();
				}

				applyCliDescriptionsIfPresent(sequence_names, cliDescriptions);

				if (nographics == false) { // start the GUI
					System.out.println("...reading data");
					ClusterData myclusterdata = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0],
							new String[0], new HashMap<String, Integer>(), eval, pval, scval, verbose, cpu,
							save_intermediate_results, cmd, blastpath, addblastvbparam, formatdbpath, referencedb,
							errbuff, input_filename);

					myclusterdata.setRoundsLimit(dorounds);

					ProgramWindow myclusterer = new ProgramWindow(myclusterdata);
					
					myclusterer.initaddedseqs(readdata.blasthits, readdata.inaln, sequence_names,
							sequence_name_internal_mapping, new int[0], readdata.posarr, readdata.maxmove,
							readdata.pval, false);
					readdata = null;
					
					myclusterer.setVisible(true);
				} else {
					System.out.println("DONE. To visualize results restart program with the -nographics F option");
				}
			}

		} else { // no need to prepare anything, just load an existing CLANS file

			if (descriptionsFilename != null && nographics && savetoname != null && dorounds < 0) {
				dorounds = 0;
			}

			if (dorounds >= 0 && savetoname != null) {
				// run in non-GUI mode if dorounds and savetoname are set
				if (!run_clans_without_gui()) {

				}

			} else { // if the reclustering is NOT the case

				if (nographics == false) { // load the input file and start the GUI

					ClusterData myclusterdata = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0],
							new String[0], new HashMap<String, Integer>(), eval, pval, scval, verbose, cpu,
							save_intermediate_results, cmd, blastpath, addblastvbparam, formatdbpath, referencedb,
							errbuff, input_filename);

					myclusterdata.setRoundsLimit(dorounds);
					myclusterdata.pendingDescriptionsFile = descriptionsFilename;

					ProgramWindow myclusterer = new ProgramWindow(myclusterdata);
					
					myclusterer.setVisible(true);

				} else { // pretty useless case that's only educational to the user
					System.out
							.println("Nothing to do!, try starting the program with the -nographics option set to false");
				}
			}
		}
		return true;
	}

	private static void applyCliDescriptionsIfPresent(String[] sequenceNames, Map<String, String> cliDescriptions) {
		if (cliDescriptions == null || sequenceNames == null) {
			return;
		}
		int updated = BitscoreAndDescriptionIO.applyDescriptions(sequenceNames, cliDescriptions);
		System.out.println("Imported descriptions from " + descriptionsFilename + ": updated " + updated + " of "
				+ sequenceNames.length + " sequences.");
	}

	/**
	 * Runs optional headless layout rounds and convex clustering on a prepared dataset, then writes it to {@code savetoname}.
	 */
	private static boolean saveHeadlessDataset(MinimalHsp[] blasthits, AminoAcidSequence[] sequences,
			String[] sequenceNames, HashMap<String, Integer> nameMapping, float[][] positions, float maxMove,
			double pvalThreshold, java.awt.Color[] colorArr, float[] colorCutoffs, String logPrefix) {
		ClusterData myclusterdata = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
				new HashMap<String, Integer>(), eval, pval, scval, verbose, cpu, save_intermediate_results, cmd,
				blastpath, addblastvbparam, formatdbpath, referencedb, errbuff, savetoname);
		myclusterdata.nographics = true;
		if (colorArr != null && colorArr.length > 0) {
			myclusterdata.colorarr = colorArr;
		}
		if (colorCutoffs != null && colorCutoffs.length > 0) {
			myclusterdata.colorcutoffs = colorCutoffs;
		}
		myclusterdata.initAddedSequences(blasthits, sequences, sequenceNames, nameMapping, positions, maxMove,
				pvalThreshold);
		if (dorounds > 0) {
			myclusterdata.setRoundsLimit(dorounds);
			ClusteringWithoutGui runner = new ClusteringWithoutGui(myclusterdata);
			if (useGpu && !save_intermediate_results) {
				ClusterMethods.iterateRounds(runner.data, dorounds, false);
			} else {
				for (int r = 0; r < dorounds; r++) {
					runner.data.rounds++;
					ClusterMethods.iterateOneRound(runner.data, false);
				}
			}
		}
		if (clusterConvex) {
			Vector<SequenceCluster> clusters = ClusterDetection.getConvex(myclusterdata.attractionValues,
					stdevCutoff, minClusterSeqNum, myclusterdata.elements, myclusterdata.cpu);
			for (SequenceCluster seqCluster : clusters) {
				myclusterdata.add_group(seqCluster.name, seqCluster.members);
			}
		}
		File savefile = new File(savetoname);
		try {
			myclusterdata.save_to_file(savefile);
			System.out.println(logPrefix + ", saving results to '" + savefile.getAbsolutePath() + "'");
			return true;
		} catch (IOException | IllegalStateException e) {
			System.err.println(e.getMessage());
			return false;
		}
	}

	/**
	 * run CLANS in command line mode. No GUI will be started. Results will be saved to a file.
	 * 
	 * @return true if run was successful
	 */
	private static boolean run_clans_without_gui() {
		System.out.println("non-graphical mode");

		if (input_filename == null) {
			System.err.println("input file is not set");
			return false;
		}

		ClusterData myclusterdata = new ClusterData(new MinimalHsp[0], new AminoAcidSequence[0], new String[0],
				new HashMap<String, Integer>(), eval, pval, scval, verbose, cpu, save_intermediate_results, cmd,
				blastpath, addblastvbparam, formatdbpath, referencedb, errbuff, input_filename);

		myclusterdata.setRoundsLimit(dorounds);
		myclusterdata.pendingDescriptionsFile = descriptionsFilename;

		ClusteringWithoutGui myclusterer = new ClusteringWithoutGui(myclusterdata);

		try {
			myclusterer.data.load_clans_file(myclusterer.data.getAbsoluteInputfileName());
		} catch (FileNotFoundException e) {
			System.err.println("file not found: " + myclusterer.data.getAbsoluteInputfileName());
			return false;
			
		} catch (ParseException e) {
			System.err.println("line " + e.getErrorOffset() + ": " + e.getMessage());
			return false;
			
		} catch (IOException e) {
			System.err.println(e.getMessage());
			return false;
		}
		
		if (pval != -1) {
			myclusterer.data.pvalue_threshold = myclusterer.data.pval;
		}

		if (initialize) {
			myclusterer.initialize();
		} else {
			myclusterer.data.compute_attraction_values();
		}

		if (dorounds > 0) {
			myclusterer.startstopthread(); // start the thread
			int waittime = 15000;// 15 seconds
			synchronized (myclusterer) {
				while (myclusterer.mythread.stop == false) {
					System.out.println("done clustering round " + myclusterer.data.roundsCompleted);
					try {
						myclusterer.wait(waittime);
					} catch (InterruptedException ie) {
						System.err.println("ERROR, interrupted wait in Main\n");
						System.exit(-5);
					}
				}
			}
		}

		if(clusterConvex) {
			Vector<SequenceCluster> clusters = ClusterDetection.getConvex(myclusterer.data.attractionValues,
			                                                            stdevCutoff,
			                                                            minClusterSeqNum,
			                                                            myclusterer.data.elements,
			                                                            myclusterer.data.cpu);
			for(int i = 0; i < clusters.size(); i++) {

				SequenceCluster seqCluster = clusters.get(i);
				myclusterer.data.add_group(seqCluster.name, seqCluster.members);
			}
		}

		File savefile = new File(savetoname);
		
		try{
			myclusterer.data.save_to_file(savefile);
		} catch (IOException e) {
			System.err.println(e.getMessage() + "\n\n" + "YOUR DATA WAS NOT SAVED!!!\nTry saving to another location.");
			return false;
		} catch (IllegalStateException e) {
			System.err.println(e.getMessage() + "\n\n" + "YOUR DATA WAS NOT SAVED!!!\nTry saving to another location.");
			return false;
		}

		System.out.println("done clustering, saving results to file '" + savefile.getAbsolutePath() + "'");
		return true;
	}

	/**
	 * parse command line arguments
	 * 
	 * @param args
	 *            the command line arguments
	 * @return true if successful
	 */
	static boolean parse_arguments(String[] args) {
		int i = 0;
		while (i < args.length) {
			if (args[i].equals("?") || args[i].equals("-?")
					|| args[i].equalsIgnoreCase("-help") || args[i].equalsIgnoreCase("--help")) {
				print_usage_help();
				System.exit(0);
			}
			if (args[i].equalsIgnoreCase("-conf") || args[i].equalsIgnoreCase("-c")) {
				// this should have been read in checkargs, so here just skip it
				i++;
				// now, i is the index of the config file
				if (i >= args.length) {
					System.err.println("Error reading -conf, missing argument.");
					return false;
				}
				i++;
				continue;
			}
			if ((args[i].equalsIgnoreCase("-infile")) || (args[i].equalsIgnoreCase("-i"))
					|| (args[i].equalsIgnoreCase("-in"))) {
				i++;
				if (i < args.length) {
					infilename = args[i];
				} else {
					System.err.println("Error reading -infile, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-infile_bitscores") || args[i].equalsIgnoreCase("-bitscores")) {
				i++;
				if (i < args.length) {
					bitscoresFilename = args[i];
					docalc = true;
				} else {
					System.err.println("Error reading -infile_bitscores, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-max_score") || args[i].equalsIgnoreCase("-maxscore")) {
				i++;
				if (i >= args.length) {
					System.err.println("Error reading -max_score, missing argument.");
					return false;
				}
				double parsed = parsePositiveDoubleOption("-max_score", args[i]);
				if (Double.isNaN(parsed)) {
					return false;
				}
				maxBitscore = parsed;
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-threshold_score") || args[i].equalsIgnoreCase("-thresholdscore")) {
				i++;
				if (i >= args.length) {
					System.err.println("Error reading -threshold_score, missing argument.");
					return false;
				}
				double parsed = parsePositiveDoubleOption("-threshold_score", args[i]);
				if (Double.isNaN(parsed)) {
					return false;
				}
				thresholdBitscore = parsed;
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-import_descriptions") || args[i].equalsIgnoreCase("-descriptions")
					|| args[i].equalsIgnoreCase("-desc")) {
				i++;
				if (i < args.length) {
					descriptionsFilename = args[i];
				} else {
					System.err.println("Error reading -import_descriptions, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-load")) || (args[i].equalsIgnoreCase("-l"))) {
				i++;
				if (i < args.length) {
					input_filename = args[i];
					docalc = false;
				} else {
					System.err.println("Error reading -load, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-initialize"))) {
				i++;
				if (i < args.length) {
					initialize = (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T"));
				} else {
					System.err.println("Error reading -initialize, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-saveto"))) {
				i++;
				if (i < args.length) {
					savetoname = args[i];
				} else {
					System.err.println("Error reading -saveto, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-clusterConvex"))) {
				i++;
				if (i < args.length) {
					clusterConvex = (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T"));
				} else {
					System.err.println("Error reading -clusterConvex, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-minClusterSeqNum")) || (args[i].equalsIgnoreCase("-min"))) {
				i++;
				if ((i) < args.length) {
					try {
						minClusterSeqNum = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from " + args[i] + " in -minClusterSeqNum.");
						return false;
					}
				} else {
					System.err.println("Error reading -minClusterSeqNum, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-stdevCutoff")) || (args[i].equalsIgnoreCase("-std"))) {
				i++;
				if ((i) < args.length) {
					try {
						stdevCutoff = Float.parseFloat(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse float from '" + args[i] + "' in -stdevCutoff");
						return false;
					}
				} else {
					System.err.println("Error reading -stdevCutoff, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-referencedb")) || (args[i].equalsIgnoreCase("-refdb"))) {
				i++;
				if (i < args.length) {
					referencedb = args[i].split("\\s+", 0);
				} else {
					System.err.println("Error reading -referencedb, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-cmd")) {
				int quotesfound = 0;
				cmd = "";
				if ((i + 1) < args.length) {
					if (args[i + 1].indexOf("\"") == -1) {// if the next elem is
															// not in quotes
						i++;
						cmd = args[i];
						i++;
						continue;
					} else {
						while (quotesfound < 2) {
							i++;
							if (i >= args.length) {
								System.err.println("Error reading -cmd, missing argument.");
								return false;
							}
							String curr = args[i];
							int qindex;
							if ((qindex = curr.indexOf("\"")) > -1) {
								quotesfound += 1;
								if (quotesfound == 1) {
									cmd += curr.substring(qindex + 1);
								}
								if (quotesfound == 2) {
									cmd += " " + curr.substring(0, qindex);
								}
								// now check if the second quote is somewhere in
								// command
								if ((qindex = cmd.indexOf("\"")) > -1) {
									quotesfound += 1;
									cmd = cmd.substring(0, cmd.indexOf("\""));
									continue;
								}
								continue;
							}
							if (quotesfound == 1) {
								cmd = cmd + " " + curr;
							}
						}
					}
				} else {
					System.err.println("Error reading -cmd, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-blastpath")) || (args[i].equalsIgnoreCase("-blast"))) {
				int quotesfound = 0;
				blastpath = "";
				blastpathExplicit = true;
				if ((i + 1) >= args.length) {
					System.err.println("Error reading -blastpath, missing argument.");
					return false;
				}
				if (args[i + 1].indexOf("\"") == -1) {// if the next elem is not in quotes
					i++;
					blastpath = args[i];
					i++;
					continue;
				} else {
					while (quotesfound < 2) {
						i++;
						if (i >= args.length) {
							System.err.println("Error reading -blastpath, missing argument.");
							return false;
						}
						String curr = args[i];
						int qindex;
						if ((qindex = curr.indexOf("\"")) > -1) {
							quotesfound++;
							if (quotesfound == 1) {// if this is the first quote
								blastpath = curr.substring(qindex + 1);
							}
							if (quotesfound == 2) {// if I found the second quote
								blastpath += " " + curr.substring(0, qindex);// add the rest
							}
							// now check if the second quote is somewhere in command
							if ((qindex = blastpath.indexOf("\"")) > -1) {
								quotesfound += 1;
								blastpath = blastpath.substring(0, blastpath.indexOf("\""));
								continue;
							}
						} else {// if this element does not contain a quote
							if (quotesfound == 1) {// but I already did find one
													// before
								blastpath += " " + curr;
							}
						}
					}
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-addblastvb"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("FALSE") || args[i].equalsIgnoreCase("F")) {
						addblastvbparam = false;
					} else {
						addblastvbparam = true;
					}
				} else {
					System.err.println("Error reading -addblastvb, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-formatdbpath")) || (args[i].equalsIgnoreCase("-fdb"))) {
				int quotesfound = 0;
				formatdbpath = "";
				formatdbpathExplicit = true;
				if ((i + 1) >= args.length) {
					System.err.println("Error reading -formatdbpath, missing argument.");
					return false;
				}
				if (args[i + 1].indexOf("\"") == -1) {// if the next elem is not in quotes
					i++;
					formatdbpath = args[i];
					i++;
					continue;
				} else {
					while (quotesfound < 2) {
						i++;
						if (i >= args.length) {
							System.err.println("Error reading -formatdbpath, missing argument.");
							return false;
						}
						String curr = args[i];
						int qindex;
						if ((qindex = curr.indexOf("\"")) > -1) {
							quotesfound += 1;
							if (quotesfound == 1) {
								formatdbpath += curr.substring(qindex + 1);
							}
							if (quotesfound == 2) {
								formatdbpath += " " + curr.substring(0, qindex);
							}
							// now check if the second quote is somewhere in formatdbpath
							if ((qindex = formatdbpath.indexOf("\"")) > -1) {
								quotesfound += 1;
								formatdbpath = formatdbpath.substring(0, formatdbpath.indexOf("\""));
								continue;
							}
							continue;
						}
						if (quotesfound == 1) {
							formatdbpath = formatdbpath + " " + curr;
						}
					}
					i++;
					continue;
				}
			}

			if ((args[i].equalsIgnoreCase("-blastblocks")) || (args[i].equalsIgnoreCase("-bb"))) {
				i++;
				if ((i) < args.length) {
					try {
						blastblocks = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from '" + args[i] + "' in -blastblocks");
						return false;
					}
				} else {
					System.err.println("Error reading -blastblocks, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-eval")) || (args[i].equalsIgnoreCase("-e"))) {
				i++;
				if ((i) < args.length) {
					try {
						eval = Double.parseDouble(args[i]);
						if (eval < pval) {
							pval = eval;
						}
					} catch (NumberFormatException e) {
						System.err.println("unable to parse double from '" + args[i] + "' in -eval");
						return false;
					}
				} else {
					System.err.println("Error reading -eval, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-pval")) || (args[i].equalsIgnoreCase("-p"))) {
				i++;
				if ((i) < args.length) {
					try {
						pval = Double.parseDouble(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse double from '" + args[i] + "' in -pval");
						return false;
					}
				} else {
					System.err.println("Error reading -pval, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-scval")) || (args[i].equalsIgnoreCase("-sc"))) {
				i++;
				if ((i) < args.length) {
					try {
						scval = Float.parseFloat(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse float from '" + args[i] + "' in -pval");
						return false;
					}
				} else {
					System.err.println("Error reading -pval, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-verbose")) || (args[i].equalsIgnoreCase("-v"))) {
				i++;
				if ((i) < args.length) {
					try {
						verbose = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from " + args[i] + " in -verbose.");
						return false;
					}
				} else {
					System.err.println("Error reading -verbose, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-cpu"))) {
				i++;
				if ((i) < args.length) {
					try {
						cpu = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from " + args[i] + " in -cpu.");
						return false;
					}
				} else {
					System.err.println("Error reading -cpu, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-dorounds") || args[i].equalsIgnoreCase("-rounds"))) {
				i++;
				if ((i) < args.length) {
					try {
						dorounds = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from " + args[i] + " in -rounds.");
						return false;
					}
				} else {
					System.err.println("Error reading -rounds, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-readblast"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("FALSE") || args[i].equalsIgnoreCase("F")) {
						readblast = false;
					} else {
						readblast = true;// default
					}
				} else {
					System.err.println("Error reading -readblast, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-lowmem"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T")) {
						lowmem = true;
					} else {
						lowmem = false;// default
					}
				} else {
					System.err.println("Error reading -lowmem, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-savepos"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T")) {
						save_intermediate_results = true;
					} else {
						save_intermediate_results = false;// default
					}
				} else {
					System.err.println("Error reading -savepos, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-docalc"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T")) {
						docalc = true;
					} else {
						docalc = false;
					}
				} else {
					System.err.println("Error reading -docalc, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-nographics"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T")) {
						nographics = true;
					} else {
						nographics = false;
					}
				} else {
					System.err.println("Error reading -nographics, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-exhaustive"))) {
				i++;
				if ((i) < args.length) {
					try {
						exhaustive = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("unable to parse int from " + args[i] + " in -exhaustive.");
						return false;
					}
					if (exhaustive > 2) {
						exhaustive = 2;
					} else if (exhaustive < 0) {
						exhaustive = 0;
					}
				} else {
					System.err.println("Error reading -exhaustive, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-olddata"))) {
				i++;
				if ((i) < args.length) {
					olddata = args[i];
				} else {
					System.err.println("Error reading -olddata, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-newseqs"))) {
				i++;
				if ((i) < args.length) {
					newseqs = args[i];
				} else {
					System.err.println("Error reading -newseqs, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if ((args[i].equalsIgnoreCase("-enrichseqs"))) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("true") || args[i].equalsIgnoreCase("t")) {
						enrichseqs = true;
					} else {
						enrichseqs = false;
					}
				} else {
					System.err.println("Error reading -enrichseqs, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-gatherseqseval")) {
				i++;
				if (i < args.length) {
					try {
						gatherseqseval = Double.parseDouble(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("ERROR: unable to parse double from " + args[i] + " in -gatherseqseval");
						return false;
					}
				} else {
					System.err.println("Error reading -gatherseqseval, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-rmseqseval")) {
				i++;
				if (i < args.length) {
					try {
						rmseqseval = Double.parseDouble(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("ERROR: unable to parse double from " + args[i] + " in -rmseqseval");
						return false;
					}
				} else {
					System.err.println("Error reading -rmseqseval, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-gpu")) {
				if ((i + 1) < args.length && (args[i + 1].equalsIgnoreCase("TRUE") || args[i + 1].equalsIgnoreCase("T")
						|| args[i + 1].equalsIgnoreCase("FALSE") || args[i + 1].equalsIgnoreCase("F"))) {
					i++;
					useGpu = args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T");
				} else {
					useGpu = true;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-layout")) {
				i++;
				if (i < args.length) {
					LayoutEngineType parsed = LayoutEngineType.parseCliName(args[i]);
					if (parsed == null) {
						System.err.println("ERROR: unknown -layout value '" + args[i]
								+ "' (expected: fr, fa2, umap, tsne, anchormap)");
						return false;
					}
					layoutEngine = parsed;
				} else {
					System.err.println("Error reading -layout, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-fixmomentum")) {
				i++;
				if (i < args.length) {
					if (args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T")) {
						fixMomentum = true;
					} else {
						fixMomentum = false;
					}
				} else {
					System.err.println("Error reading -fixmomentum, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-maxenrichseqsnum")) {
				i++;
				if (i < args.length) {
					try {
						maxenrichseqsnum = Integer.parseInt(args[i]);
					} catch (NumberFormatException e) {
						System.err.println("ERROR: unable to parse int from " + args[i] + " in -maxenrichseqsnum");
						return false;
					}
				} else {
					System.err.println("Error reading -maxenrichseqsnum, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-blastpgp") || args[i].equalsIgnoreCase("-legacyblast")) {
				if ((i + 1) < args.length && (args[i + 1].equalsIgnoreCase("TRUE") || args[i + 1].equalsIgnoreCase("T")
						|| args[i + 1].equalsIgnoreCase("FALSE") || args[i + 1].equalsIgnoreCase("F"))) {
					i++;
					useLegacyBlast = args[i].equalsIgnoreCase("TRUE") || args[i].equalsIgnoreCase("T");
				} else {
					useLegacyBlast = true;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-mt_mode") || args[i].equalsIgnoreCase("-mtmode")) {
				i++;
				if (i < args.length) {
					try {
						int parsedMode = Integer.parseInt(args[i]);
						if (parsedMode < 0 || parsedMode > 2) {
							System.err.println("ERROR: -mt_mode must be 0, 1, or 2 (got " + parsedMode + ")");
							return false;
						}
						mtMode = parsedMode;
					} catch (NumberFormatException e) {
						System.err.println("ERROR: unable to parse int from " + args[i] + " in -mt_mode");
						return false;
					}
				} else {
					System.err.println("Error reading -mt_mode, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			if (args[i].equalsIgnoreCase("-tmpblasthsp") || args[i].equalsIgnoreCase("-blastsavefile")) {
				i++;
				if (i < args.length) {
					saveblastname = args[i];
					saveblastnameExplicit = true;
				} else {
					System.err.println("Error reading -tmpblasthsp, missing argument.");
					return false;
				}
				i++;
				continue;
			}

			System.err.println("unknown option " + args[i]);
			return false;
		}
		if (maxBitscore > 0.0 && thresholdBitscore > 0.0 && maxBitscore < thresholdBitscore) {
			System.err.println("ERROR: -max_score (" + maxBitscore + ") cannot be less than -threshold_score ("
					+ thresholdBitscore + ").");
			return false;
		}
		return true;
	}

	private static double parsePositiveDoubleOption(String flagName, String rawValue) {
		try {
			double parsed = Double.parseDouble(rawValue);
			if (Double.isNaN(parsed) || Double.isInfinite(parsed) || parsed <= 0.0) {
				System.err.println("ERROR: " + flagName + " must be a finite number > 0 (got " + rawValue + ")");
				return Double.NaN;
			}
			return parsed;
		} catch (NumberFormatException e) {
			System.err.println("ERROR: unable to parse number from '" + rawValue + "' in " + flagName);
			return Double.NaN;
		}
	}

	/**
	 * parse a configuration file
	 * 
	 * @param filename
	 *            the configuration filename
	 * @return true if successful
	 */
	static boolean parse_configuration_file(String filename) {
		try {
			BufferedReader infile = new BufferedReader(new FileReader(filename));
			String inline;
			int enddata = 0;

			while ((inline = infile.readLine()) != null) {
				inline = inline.trim();

				if ((enddata = inline.indexOf("#")) > -1) {// if this is a line with a comment on it

					if (enddata > 1) {// if I have some data on this line
						inline = inline.substring(0, enddata);
						if ((parse_arguments(inline.split("\\s", 0))) == false) {
							System.err.println("Error reading on line " + inline);
							infile.close();
							return false;
						}
					} else {
						continue;
					}

				} else {// if this line has no comment on it
					if (inline.length() > 0) {
						if ((parse_arguments(inline.split("\\s", 0))) == false) {
							System.err.println("Error reading on line " + inline);
							infile.close();
							return false;
						}
					}
				}
			}
			infile.close();

		} catch (IOException e) {
			System.err.println("IOError reading from " + filename);
			return false;
		}
		return true;
	}

	/**
	 * check whether there is a configuration file in the argument list
	 * 
	 * @param args
	 *            the command line parameters
	 * @return true if there is a config file parameter followed by a configuration file name
	 */
	static boolean get_configuration_file_argument(String[] args) {
		for (int i = 0; i < args.length; i++) {

			if ((args[i].equalsIgnoreCase("-conf")) || (args[i].equalsIgnoreCase("-c"))) {
				if ((i + 1) < args.length) {
					conffilename = args[i + 1];
				} else {
					return false;
				}
			}

		}
		return true;
	}
}
