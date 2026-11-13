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

			ClusterMethods.iterateOneRound(data, optimizeOnlySelectedSequences);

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
}
