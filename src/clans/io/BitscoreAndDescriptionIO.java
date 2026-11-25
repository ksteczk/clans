package clans.io;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalHsp;

/**
 * Loads pairwise sequence/object similarity files ({@code id1 TAB id2 TAB score}) into
 * synthetic CLANS BLAST HSPs with E-values and imports object descriptions ({@code id TAB description}).
 */
public final class BitscoreAndDescriptionIO {

    private static final double DIRECT_BITSCORE_MAX = 900.0;
    private static final double TARGET_MAX_NEG_LOG10 = 300.0;
    private static final double THRESHOLD_EVALUE = 0.001;
    private static final double THRESHOLD_NEG_LOG10 = 3.0;
    private static final double BELOW_THRESHOLD_MAX_EVALUE = 0.1;

    private BitscoreAndDescriptionIO() {
    }

    /**
     * Parsed dataset returned by {@link #loadBitscores(File, double)}.
     */
    public static final class BitscoreImportResult {
        public final AminoAcidSequence[] sequences;
        public final String[] sequenceNames;
        public final HashMap<String, Integer> nameMapping;
        public final MinimalHsp[] blasthits;
        public final double maxScore;
        public final double minSyntheticEvalue;
        public final boolean usedScaledMapping;
        public final double exponentScale;
        public final double maxScoreCap;
        public final double thresholdScore;

        public BitscoreImportResult(
                AminoAcidSequence[] sequences,
                String[] sequenceNames,
                HashMap<String, Integer> nameMapping,
                MinimalHsp[] blasthits,
                double maxScore,
                double minSyntheticEvalue,
                boolean usedScaledMapping,
                double exponentScale) {
            this(sequences, sequenceNames, nameMapping, blasthits, maxScore, minSyntheticEvalue, usedScaledMapping,
                    exponentScale, -1.0, -1.0);
        }

        public BitscoreImportResult(
                AminoAcidSequence[] sequences,
                String[] sequenceNames,
                HashMap<String, Integer> nameMapping,
                MinimalHsp[] blasthits,
                double maxScore,
                double minSyntheticEvalue,
                boolean usedScaledMapping,
                double exponentScale,
                double maxScoreCap,
                double thresholdScore) {
            this.sequences = sequences;
            this.sequenceNames = sequenceNames;
            this.nameMapping = nameMapping;
            this.blasthits = blasthits;
            this.maxScore = maxScore;
            this.minSyntheticEvalue = minSyntheticEvalue;
            this.usedScaledMapping = usedScaledMapping;
            this.exponentScale = exponentScale;
            this.maxScoreCap = maxScoreCap;
            this.thresholdScore = thresholdScore;
        }
    }

    private static final class RawEdge {
        final int query;
        final int hit;
        final double score;

        RawEdge(int query, int hit, double score) {
            this.query = query;
            this.hit = hit;
            this.score = score;
        }
    }

    /**
     * Converts a non-negative similarity/bit-score (0 .. +inf, higher = stronger) into a monotonic
     * synthetic E-value suitable for CLANS P-value filtering and clustering.
     * Uses exact Karlin-Altschul base-2 decay {@code 2^(-score)} when {@code maxScore <= 900},
     * smoothly switching to {@code 10^(-(300/maxScore)*score)} above 900 to prevent IEEE-754 underflow.
     */
    public static double convertScoreToSyntheticEvalue(double score, double maxScore) {
        if (score <= 0.0 || Double.isNaN(score) || Double.isInfinite(score)) {
            return 1.0;
        }
        if (maxScore <= DIRECT_BITSCORE_MAX) {
            return Math.max(Double.MIN_NORMAL, Math.pow(2.0, -score));
        }
        double scale = TARGET_MAX_NEG_LOG10 / maxScore;
        return Math.max(1e-300, Math.pow(10.0, -scale * score));
    }

    /**
     * Converts a non-negative similarity score into a synthetic E-value with optional upper cap
     * ({@code maxScoreCap > 0}) and threshold anchor ({@code thresholdScore > 0}).
     * When {@code thresholdScore > 0}: scores at {@code thresholdScore} map to {@code 0.001}; scores
     * in {@code [0, thresholdScore]} scale linearly from {@code 0.1} down to {@code 0.001}; and
     * scores in {@code (thresholdScore, effectiveMax]} scale exponentially to {@code 1e-300}.
     */
    public static double convertScoreToSyntheticEvalue(
            double score, double maxScore, double maxScoreCap, double thresholdScore) {
        if (Double.isNaN(score) || Double.isInfinite(score) || score <= 0.0) {
            return (thresholdScore > 0.0) ? BELOW_THRESHOLD_MAX_EVALUE : 1.0;
        }
        double effectiveMax = (maxScoreCap > 0.0) ? maxScoreCap : maxScore;
        double effectiveScore = (maxScoreCap > 0.0) ? Math.min(score, maxScoreCap) : score;
        if (thresholdScore > 0.0) {
            if (effectiveScore <= thresholdScore) {
                double frac = effectiveScore / thresholdScore;
                return THRESHOLD_EVALUE + (BELOW_THRESHOLD_MAX_EVALUE - THRESHOLD_EVALUE) * (1.0 - frac);
            }
            if (effectiveMax <= thresholdScore) {
                return THRESHOLD_EVALUE;
            }
            double t = Math.min(1.0, (effectiveScore - thresholdScore) / (effectiveMax - thresholdScore));
            double negLog10 = THRESHOLD_NEG_LOG10 + (TARGET_MAX_NEG_LOG10 - THRESHOLD_NEG_LOG10) * t;
            return Math.max(1e-300, Math.pow(10.0, -negLog10));
        }
        return convertScoreToSyntheticEvalue(effectiveScore, effectiveMax);
    }

    /**
     * Reads a pairwise score file ({@code id1 TAB id2 TAB score}) using default scaling.
     */
    public static BitscoreImportResult loadBitscores(File inputFile, double maxEval)
            throws IOException, ParseException {
        return loadBitscores(inputFile, maxEval, -1.0, -1.0);
    }

    /**
     * Reads a pairwise score file ({@code id1 TAB id2 TAB score}) and constructs synthetic HSPs and
     * stub {@link AminoAcidSequence} records matching CLANS internal naming conventions, applying
     * optional {@code maxScoreCap} and {@code thresholdScore} anchors and skipping a header row if
     * the first data line has a non-numeric score column.
     */
    public static BitscoreImportResult loadBitscores(
            File inputFile, double maxEval, double maxScoreCap, double thresholdScore)
            throws IOException, ParseException {
        if (inputFile == null || !inputFile.exists()) {
            throw new FileNotFoundException("Bitscore input file not found: " + inputFile);
        }
        if (maxScoreCap > 0.0 && thresholdScore > 0.0 && maxScoreCap < thresholdScore) {
            throw new IllegalArgumentException(
                    "max_score (" + maxScoreCap + ") cannot be smaller than threshold_score (" + thresholdScore + ")");
        }

        LinkedHashMap<String, Integer> idToIndex = new LinkedHashMap<>();
        List<RawEdge> rawEdges = new ArrayList<>();
        double observedMaxScore = 0.0;

        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(new FileInputStream(inputFile), StandardCharsets.UTF_8))) {
            String line;
            int lineNum = 0;
            boolean checkedFirstContentLine = false;
            while ((line = reader.readLine()) != null) {
                lineNum++;
                String trimmed = line.trim();
                if (trimmed.isEmpty() || trimmed.startsWith("#") || trimmed.startsWith("//")) {
                    continue;
                }

                String[] parts = line.split("\t", -1);
                if (parts.length < 3) {
                    parts = trimmed.split("\\s+");
                }
                if (parts.length != 3) {
                    throw new ParseException(
                            "Expected 3 columns (id1<TAB>id2<TAB>score), found " + parts.length + " on line: " + trimmed,
                            lineNum);
                }

                boolean isFirstContentLine = !checkedFirstContentLine;
                checkedFirstContentLine = true;

                String id1 = stripLeadingChevron(parts[0].trim());
                String id2 = stripLeadingChevron(parts[1].trim());
                String scoreStr = parts[2].trim();

                double score;
                try {
                    score = Double.parseDouble(scoreStr);
                } catch (NumberFormatException e) {
                    if (isFirstContentLine) {
                        continue;
                    }
                    throw new ParseException("Unable to parse numeric score from '" + scoreStr + "'", lineNum);
                }
                if (id1.isEmpty() || id2.isEmpty()) {
                    throw new ParseException("Empty sequence identifier on line " + lineNum, lineNum);
                }
                if (Double.isNaN(score) || Double.isInfinite(score) || score < 0.0) {
                    if (isFirstContentLine && Double.isNaN(score)) {
                        continue;
                    }
                    throw new ParseException(
                            "Score must be a finite number >= 0 (got " + scoreStr + ")", lineNum);
                }

                int qIdx = registerId(idToIndex, id1);
                int hIdx = registerId(idToIndex, id2);
                if (qIdx == hIdx || score == 0.0) {
                    continue;
                }
                double cappedScore = (maxScoreCap > 0.0) ? Math.min(score, maxScoreCap) : score;
                if (cappedScore > observedMaxScore) {
                    observedMaxScore = cappedScore;
                }
                rawEdges.add(new RawEdge(qIdx, hIdx, cappedScore));
            }
        }

        double effectiveMaxScore = (maxScoreCap > 0.0) ? maxScoreCap : observedMaxScore;
        if (thresholdScore > 0.0 && effectiveMaxScore < thresholdScore) {
            effectiveMaxScore = thresholdScore;
        }

        int seqCount = idToIndex.size();
        AminoAcidSequence[] sequences = new AminoAcidSequence[seqCount];
        String[] sequenceNames = new String[seqCount];
        HashMap<String, Integer> nameMapping = new HashMap<>((int) (seqCount / 0.75) + 1);
        int idx = 0;
        for (String originalId : idToIndex.keySet()) {
            sequenceNames[idx] = originalId;
            String internalName = "sequence" + idx;
            sequences[idx] = new AminoAcidSequence(internalName, "");
            nameMapping.put(internalName, idx);
            idx++;
        }

        boolean scaled = (thresholdScore > 0.0) || (effectiveMaxScore > DIRECT_BITSCORE_MAX);
        double scale;
        if (thresholdScore > 0.0) {
            scale = (effectiveMaxScore > thresholdScore)
                    ? ((TARGET_MAX_NEG_LOG10 - THRESHOLD_NEG_LOG10) / (effectiveMaxScore - thresholdScore))
                    : 0.0;
        } else {
            scale = scaled ? (TARGET_MAX_NEG_LOG10 / effectiveMaxScore) : Math.log10(2.0);
        }
        double minSyntheticE = 1.0;

        LinkedHashMap<Long, MinimalHsp> hspMap = new LinkedHashMap<>(Math.max(16, rawEdges.size()));
        for (RawEdge edge : rawEdges) {
            double syntheticE = convertScoreToSyntheticEvalue(
                    edge.score, effectiveMaxScore, maxScoreCap, thresholdScore);
            if (maxEval >= 0.0 && syntheticE > maxEval) {
                continue;
            }
            if (syntheticE < minSyntheticE) {
                minSyntheticE = syntheticE;
            }
            long pairKey = (((long) edge.query) << 32) | (edge.hit & 0xFFFFFFFFL);
            MinimalHsp existing = hspMap.get(pairKey);
            if (existing != null) {
                existing.addpval(syntheticE);
            } else {
                hspMap.put(pairKey, new MinimalHsp(edge.query, edge.hit, syntheticE));
            }
        }

        MinimalHsp[] blasthits = hspMap.values().toArray(new MinimalHsp[0]);
        return new BitscoreImportResult(
                sequences, sequenceNames, nameMapping, blasthits, effectiveMaxScore, minSyntheticE, scaled, scale,
                maxScoreCap, thresholdScore);
    }

    /**
     * Reads a tab-delimited descriptions file ({@code id TAB description}), falling back to
     * first-whitespace splitting when no tab character is present on a line.
     */
    public static Map<String, String> loadDescriptions(File inputFile) throws IOException {
        if (inputFile == null || !inputFile.exists()) {
            throw new FileNotFoundException("Descriptions file not found: " + inputFile);
        }
        Map<String, String> descriptions = new LinkedHashMap<>();
        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(new FileInputStream(inputFile), StandardCharsets.UTF_8))) {
            String line;
            while ((line = reader.readLine()) != null) {
                String trimmed = line.trim();
                if (trimmed.isEmpty() || trimmed.startsWith("#") || trimmed.startsWith("//")) {
                    continue;
                }
                String rawId;
                String rawDesc;
                int tabIdx = line.indexOf('\t');
                if (tabIdx >= 0) {
                    rawId = line.substring(0, tabIdx).trim();
                    rawDesc = line.substring(tabIdx + 1).trim();
                } else {
                    String[] parts = trimmed.split("\\s+", 2);
                    if (parts.length < 2) {
                        continue;
                    }
                    rawId = parts[0].trim();
                    rawDesc = parts[1].trim();
                }
                String id = stripLeadingChevron(rawId);
                String desc = rawDesc.replaceAll("[\\r\\n]+", " ").replace('\t', ' ').trim();
                if (!id.isEmpty() && !desc.isEmpty()) {
                    descriptions.put(id, desc);
                }
            }
        }
        return descriptions;
    }

    /**
     * Applies loaded {@code id -> description} annotations onto {@code sequenceNames}, matching either the
     * full current header or its leading ID token, and returns how many entries were updated.
     */
    public static int applyDescriptions(String[] sequenceNames, Map<String, String> descriptions) {
        if (sequenceNames == null || descriptions == null || descriptions.isEmpty()) {
            return 0;
        }
        int updatedCount = 0;
        for (int i = 0; i < sequenceNames.length; i++) {
            String current = sequenceNames[i];
            if (current == null) {
                continue;
            }
            String trimmed = current.trim();
            String firstToken = extractLeadingId(trimmed);
            String desc = descriptions.get(trimmed);
            String matchedId = trimmed;
            if (desc == null && !firstToken.isEmpty()) {
                desc = descriptions.get(firstToken);
                matchedId = firstToken;
            }
            if (desc == null || desc.isEmpty()) {
                continue;
            }
            String formatted;
            if (desc.equals(matchedId) || desc.startsWith(matchedId + " ")) {
                formatted = desc;
            } else {
                formatted = matchedId + " " + desc;
            }
            sequenceNames[i] = formatted;
            updatedCount++;
        }
        return updatedCount;
    }

    private static int registerId(LinkedHashMap<String, Integer> idToIndex, String id) {
        Integer existing = idToIndex.get(id);
        if (existing != null) {
            return existing.intValue();
        }
        int next = idToIndex.size();
        idToIndex.put(id, next);
        return next;
    }

    private static String stripLeadingChevron(String id) {
        if (id != null && id.startsWith(">")) {
            return id.substring(1).trim();
        }
        return id;
    }

    private static String extractLeadingId(String header) {
        if (header == null || header.isEmpty()) {
            return "";
        }
        for (int i = 0; i < header.length(); i++) {
            if (Character.isWhitespace(header.charAt(i))) {
                return header.substring(0, i);
            }
        }
        return header;
    }
}
