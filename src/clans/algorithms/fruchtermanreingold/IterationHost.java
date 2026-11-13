package clans.algorithms.fruchtermanreingold;

/**
 * Decoupled lifecycle and UI callback interface for {@link IterationsComputerThread}.
 * Keeps the Fruchterman-Reingold compute package free of Swing/AWT dependencies.
 */
public interface IterationHost {

    void onIterationStarted();

    void onRoundsProgress();

    void onRoundsLimitReached(String completionMessage);

    void waitUntilReadyForNextRound();

    void syncChangedOptionsIfNeeded();

    Object getSelectedSequencesLock();

    boolean shouldOptimizeOnlySelectedSequences();

    int getDetailLevel();

    void onRoundCompleted(int round, double currcool, float tmpcool, boolean nographics);

    void onAbsoluteZeroReached();

    void onComputationFinished();
}
