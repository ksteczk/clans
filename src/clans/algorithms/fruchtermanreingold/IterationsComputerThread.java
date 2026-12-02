package clans.algorithms.fruchtermanreingold;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintWriter;

import clans.io.FileHandling;
import clans.model.ClusterData;

/**
 * Class that handles the actual iteration computation without direct GUI coupling.
 */
public class IterationsComputerThread extends java.lang.Thread {

	private final IterationHost host;
	private final ClusterData data;

	public IterationsComputerThread(IterationHost host, ClusterData data) {
		this.host = host;
		this.data = data;

		setName("IterationsComputerThread");
	}

	@Override
	public void run() {

		data.roundsCompleted = 0;

		while (!Thread.currentThread().isInterrupted()) {
			data.rounds++;
			host.onIterationStarted();
			if (data.hasRoundsLimit()) {
				data.roundsCompleted++;

				if (data.roundsCompleted < data.getRoundsLimit()) {
					host.onRoundsProgress();

				} else {
					Thread.currentThread().interrupt();
					String completionMessage = "completed the planned " + data.getRoundsLimit() + " rounds";
					host.onRoundsLimitReached(completionMessage);
					break;
				}
			}

			host.waitUntilReadyForNextRound();

			if (data.changedvals) {
				host.syncChangedOptionsIfNeeded();
				data.changedvals = false;
			}

			boolean optimizeOnlySelectedSequences;
			synchronized (host.getSelectedSequencesLock()) {
				optimizeOnlySelectedSequences = host.shouldOptimizeOnlySelectedSequences();

				if (optimizeOnlySelectedSequences) {

					if ((data.selectedSequencesIndices.length == 0)
							|| (data.selectedSequencesIndices.length == data.elements)) {
						optimizeOnlySelectedSequences = false;

					} else {
						data.selectedSequencesIndicesStableCopy = new int[data.selectedSequencesIndices.length];
						System.arraycopy(data.selectedSequencesIndices, 0, data.selectedSequencesIndicesStableCopy, 0,
								data.selectedSequencesIndices.length);
					}
				}
			}

			boolean gpuRequested = (data.frEngine != null)
					? data.frEngine.isUseGpu()
					: FruchtermanReingoldEngine.useGpuDefault;
			int skip = Math.max(1, host.getSkipRounds());
			if (gpuRequested && skip > 1 && !(host.getDetailLevel() == 0 && data.save_intermediate_results)) {
				// Align first GPU batch to the next multiple of `skip` so GUI repaints (round % skip == 0)
				// still trigger when resuming from an arbitrary CPU round (e.g. round 64 with skip=100 -> 100, 200, ...).
				int roundBeforeBatch = data.rounds - 1;
				int batch = computeAlignedGpuBatchSize(roundBeforeBatch, skip);
				if (data.hasRoundsLimit()) {
					int remaining = data.getRoundsLimit() - data.roundsCompleted;
					if (remaining < batch) {
						batch = Math.max(1, remaining);
					}
				}
				// Remember that data.rounds and data.roundsCompleted were already incremented by 1 at top of loop
				data.rounds = roundBeforeBatch;
				ClusterMethods.iterateRounds(data, batch, optimizeOnlySelectedSequences);
				if (data.hasRoundsLimit() && batch > 1) {
					data.roundsCompleted += (batch - 1);
				}
			} else {
				ClusterMethods.iterateOneRound(data, optimizeOnlySelectedSequences);
			}

			if (host.getDetailLevel() == 0 && data.save_intermediate_results) {
				try {
					PrintWriter outwriter = new PrintWriter(new BufferedWriter(new FileWriter(
							data.getIntermediateResultfileName())));

					outwriter.println("sequences: " + data.positions.length);
					outwriter.println("values: ");
					outwriter.println("minattract " + data.minattract);
					outwriter.println("maxmove " + data.maxmove);
					outwriter.println("cooling " + data.cooling);
					outwriter.println("currcool " + data.currcool);
					outwriter.println("mineval " + data.mineval);
					outwriter.println("minpval " + data.pvalue_threshold);
					outwriter.println("repfactor " + data.repfactor);
					outwriter.println("attfactor " + data.attfactor);
					outwriter.println("dampening " + data.dampening);
					outwriter.println("rounds " + data.rounds);

					FileHandling.save_semicolon_delimited_positions(outwriter, data.positions);

					outwriter.flush();
					outwriter.close();

				} catch (IOException e) {
					System.err.println("unable to save positions to " + data.getIntermediateResultfileName());
					e.printStackTrace();
				}
			}

			data.posarr = data.positions;
			float tmpcool = (((float) ((int) (data.currcool * 100000))) / 100000);
			host.onRoundCompleted(data.rounds, data.currcool, tmpcool, data.nographics);
			if (tmpcool <= 1e-5) {
				Thread.currentThread().interrupt();
				host.onAbsoluteZeroReached();
			}
		}

		host.onComputationFinished();
	}

	/**
	 * Computes the GPU batch size needed to land on the next multiple of {@code skipRounds}
	 * starting from {@code roundBeforeBatch}.
	 */
	public static int computeAlignedGpuBatchSize(int roundBeforeBatch, int skipRounds) {
		int skip = Math.max(1, skipRounds);
		int remainder = Math.floorMod(roundBeforeBatch, skip);
		return (remainder == 0) ? skip : (skip - remainder);
	}
}
