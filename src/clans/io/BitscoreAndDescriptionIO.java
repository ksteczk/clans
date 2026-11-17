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

        public BitscoreImportResult(
                AminoAcidSequence[] sequences,
                String[] sequenceNames,
                HashMap<String, Integer> nameMapping,
                MinimalHsp[] blasthits,
                double maxScore,
                double minSyntheticEvalue,
                boolean usedScaledMapping,
                double exponentScale) {
            this.sequences = sequences;
            this.sequenceNames = sequenceNames;
            this.nameMapping = nameMapping;
            this.blasthits = blasthits;
            this.maxScore = maxScore;
            this.minSyntheticEvalue = minSyntheticEvalue;
            this.usedScaledMapping = usedScaledMapping;
            this.exponentScale = exponentScale;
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
     * Reads a pairwise score file ({@code id1 TAB id2 TAB score}) and constructs synthetic HSPs and
     * stub {@link AminoAcidSequence} records matching CLANS internal naming conventions.
     */
    public static BitscoreImportResult loadBitscores(File inputFile, double maxEval)
            throws IOException, ParseException {
        if (inputFile == null || !inputFile.exists()) {
            throw new FileNotFoundException("Bitscore input file not found: " + inputFile);
        }

        LinkedHashMap<String, Integer> idToIndex = new LinkedHashMap<>();
        List<RawEdge> rawEdges = new ArrayList<>();
        double maxScore = 0.0;

        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(new FileInputStream(inputFile), StandardCharsets.UTF_8))) {
            String line;
            int lineNum = 0;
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

                String id1 = stripLeadingChevron(parts[0].trim());
                String id2 = stripLeadingChevron(parts[1].trim());
                String scoreStr = parts[2].trim();
                if (id1.isEmpty() || id2.isEmpty()) {
                    throw new ParseException("Empty sequence identifier on line " + lineNum, lineNum);
                }

                double score;
                try {
                    score = Double.parseDouble(scoreStr);
                } catch (NumberFormatException e) {
                    throw new ParseException("Unable to parse numeric score from '" + scoreStr + "'", lineNum);
                }
                if (Double.isNaN(score) || Double.isInfinite(score) || score < 0.0) {
                    throw new ParseException(
                            "Score must be a finite number >= 0 (got " + scoreStr + ")", lineNum);
                }

                int qIdx = registerId(idToIndex, id1);
                int hIdx = registerId(idToIndex, id2);
                if (qIdx == hIdx || score == 0.0) {
                    continue;
                }
                if (score > maxScore) {
                    maxScore = score;
                }
                rawEdges.add(new RawEdge(qIdx, hIdx, score));
            }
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

        boolean scaled = maxScore > DIRECT_BITSCORE_MAX;
        double scale = scaled ? (TARGET_MAX_NEG_LOG10 / maxScore) : (Math.log10(2.0));
        double minSyntheticE = 1.0;

        LinkedHashMap<Long, MinimalHsp> hspMap = new LinkedHashMap<>(Math.max(16, rawEdges.size()));
        for (RawEdge edge : rawEdges) {
            double syntheticE = convertScoreToSyntheticEvalue(edge.score, maxScore);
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
                sequences, sequenceNames, nameMapping, blasthits, maxScore, minSyntheticE, scaled, scale);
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
