package clans;

import static org.junit.jupiter.api.Assertions.*;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Set;
import java.util.Vector;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import clans.algorithms.ClusterDetection;
import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine;
import clans.algorithms.fruchtermanreingold.LayoutEngineType;
import clans.io.ClusterDataLoadHelper;
import clans.model.ClusterData;
import clans.model.SequenceCluster;
import clans.model.SequenceGroup;
import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalAttractionValue;
import clans.model.proteins.MinimalHsp;

/**
 * Unit and regression tests verifying all bug fixes, consistency fixes,
 * and numerical/memory optimizations from the codebase audit.
 */
public class AuditFixesAndOptimizationTest {

    @TempDir
    Path tempDir;

    private static ClusterData newEmptyClusterData(String inputFile, int cpu) {
        return new ClusterData(
                new MinimalHsp[0],
                new AminoAcidSequence[0],
                new String[0],
                new HashMap<String, Integer>(),
                10.0, 0.1, -1.0f, 0, cpu, false,
                "", "blastp ", true, "makeblastdb -dbtype prot", new String[0],
                new StringBuffer(), inputFile);
    }

    @Test
    public void testMinimalHspAndAttractionValueHashDistributionAndComparable() {
        Set<Integer> hspHashes = new HashSet<>();
        Set<Integer> attHashes = new HashSet<>();
        // Previously, (q + k, h - 31*k) produced identical hash codes for all k
        int baseQ = 100;
        int baseH = 50000;
        for (int k = 0; k < 1000; k++) {
            int q = baseQ + k;
            int h = baseH - 31 * k;
            MinimalHsp hsp = new MinimalHsp(q, h, 1e-10);
            MinimalAttractionValue att = new MinimalAttractionValue(q, h, 0.5f);
            hspHashes.add(hsp.hashCode());
            attHashes.add(att.hashCode());
        }
        assertTrue(hspHashes.size() > 990, "Expected collision-free diagonal hashes for MinimalHsp, got " + hspHashes.size());
        assertTrue(attHashes.size() > 990, "Expected collision-free diagonal hashes for MinimalAttractionValue, got " + attHashes.size());

        MinimalHsp h1 = new MinimalHsp(1, 2);
        MinimalHsp h2 = new MinimalHsp(1, 3);
        assertTrue(h1.compareTo(h2) < 0);
        assertEquals(0, h1.compareTo(new MinimalHsp(1, 2)));
    }

    @Test
    public void testWeightBlockParsingRoundTrip() throws Exception {
        File clansFile = tempDir.resolve("weighted.clans").toFile();
        String content = String.join("\n",
                "sequences=3",
                "<param>",
                "attfactor=10.0",
                "repfactor=0.5",
                "</param>",
                "<seq>",
                ">seqA",
                "ACDEFGHIK",
                ">seqB",
                "LMNPQRSTV",
                ">seqC",
                "WYACDEFGH",
                "</seq>",
                "<weight>",
                ">seqA",
                "1.75",
                ">seqB",
                "0.25",
                ">seqC",
                "2.5",
                "</weight>",
                "<pos>",
                "0 0.1 0.2 0.3",
                "1 0.4 0.5 0.6",
                "2 0.7 0.8 0.9",
                "</pos>",
                "<hsp>",
                "0 1: 1e-20",
                "</hsp>",
                "");
        Files.writeString(clansFile.toPath(), content, StandardCharsets.UTF_8);

        ClusterDataLoadHelper loaded = ClusterData.load_run_from_file(clansFile);
        assertNotNull(loaded.weights, "Weights array must be parsed");
        assertEquals(3, loaded.weights.length);
        assertEquals(1.75f, loaded.weights[0], 1e-6f);
        assertEquals(0.25f, loaded.weights[1], 1e-6f);
        assertEquals(2.50f, loaded.weights[2], 1e-6f);
    }

    @Test
    public void testAppendGroupsAndClustersDoesNotCorruptElementsCount() throws Exception {
        File tinyFile = new File("tests/data/0_tiny.clans");
        ClusterData data = newEmptyClusterData(tinyFile.getAbsolutePath(), 1);
        data.load_clans_file(tinyFile.getAbsolutePath());
        assertEquals(49, data.elements);
        int initialGroups = data.seqgroupsvec.size();

        // Create a group file containing a subset of 3 sequences from 0_tiny.clans
        String firstSeqToken = data.sequence_names[0].split("\\s+")[0];
        String secondSeqToken = data.sequence_names[1].split("\\s+")[0];
        String thirdSeqToken = data.sequence_names[2].split("\\s+")[0];

        File groupFile = tempDir.resolve("extra_groups.clans").toFile();
        String groupContent = String.join("\n",
                "<seq>",
                ">" + firstSeqToken,
                "AAA",
                ">" + secondSeqToken,
                "CCC",
                ">" + thirdSeqToken,
                "GGG",
                "</seq>",
                "<seqgroups>",
                "name=AuditGroup",
                "type=0",
                "size=8",
                "hide=0",
                "color=255;0;0;255",
                "numbers=0;1;2;",
                "</seqgroups>",
                "");
        Files.writeString(groupFile.toPath(), groupContent, StandardCharsets.UTF_8);

        data.append_groups_or_clusters_from_file(groupFile);
        assertEquals(49, data.elements, "data.elements must remain 49 after appending a 3-element group");
        assertEquals(initialGroups + 1, data.seqgroupsvec.size());
        SequenceGroup added = data.seqgroupsvec.lastElement();
        assertEquals("AuditGroup", added.name);
        assertArrayEquals(new int[] { 0, 1, 2 }, added.sequences);

        // Also test <ids> + <clusters> file import early return and quote/space parsing
        File idsFile = tempDir.resolve("extra_ids.txt").toFile();
        String idsContent = String.join("\n",
                "<ids>",
                "0 \"" + firstSeqToken + "\"",
                "1 \"" + secondSeqToken + " description\"",
                "</ids>",
                "<clusters>",
                "offset=0.5",
                "<cluster>",
                "name=ImportedCluster",
                "size=2",
                "elements=0;1;",
                "</cluster>",
                "</clusters>",
                "");
        Files.writeString(idsFile.toPath(), idsContent, StandardCharsets.UTF_8);
        data.append_groups_or_clusters_from_file(idsFile);
        assertEquals(49, data.elements);
        assertEquals(initialGroups + 2, data.seqgroupsvec.size());
    }

    @Test
    public void testGetTotalNumberOfConnectionsAndRemoveGroupBounds() {
        ClusterData data = newEmptyClusterData(null, 1);
        data.blasthits = null;
        data.attractionValues = null;
        assertEquals(0, data.getTotalNumberOfConnections(), "Must return 0 when both blasthits and attractionValues are null");

        data.attractionValues = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, 0.8f),
                new MinimalAttractionValue(1, 2, 0.5f)
        };
        assertEquals(2, data.getTotalNumberOfConnections(), "Must return attractionValues.length in attvals mode");

        data.blasthits = new MinimalHsp[] {
                new MinimalHsp(0, 1, 1e-10),
                new MinimalHsp(1, 2, 1e-8),
                new MinimalHsp(0, 2, 1e-5)
        };
        assertEquals(3, data.getTotalNumberOfConnections(), "Must return blasthits.length when blasthits are present");

        data.seqgroupsvec.clear();
        SequenceGroup g = new SequenceGroup();
        g.name = "G1";
        g.sequences = new int[] { 0 };
        data.seqgroupsvec.add(g);

        assertThrows(IndexOutOfBoundsException.class, () -> data.remove_group(-1));
        assertThrows(IndexOutOfBoundsException.class, () -> data.remove_group(1));
        data.remove_group(0);
        assertEquals(0, data.seqgroupsvec.size());
    }

    @Test
    public void testSingleLinkageDeepChainNoStackOverflow() {
        int n = 20000;
        MinimalAttractionValue[] chain = new MinimalAttractionValue[n - 1];
        for (int i = 0; i < n - 1; i++) {
            chain[i] = new MinimalAttractionValue(i, i + 1, 0.9f);
        }
        Vector<SequenceCluster> clusters = ClusterDetection.getlinkage(chain, 1, 2, n);
        assertEquals(1, clusters.size());
        assertEquals(n, clusters.get(0).members.length);
    }

    @Test
    public void testConvexClusteringLargeNNoIntegerOverflow() {
        // N = 50000 > 46341 (where seqNum * (seqNum - 1) previously overflowed 32-bit int to a negative value)
        int n = 50000;
        MinimalAttractionValue[] clique = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, 1.0f),
                new MinimalAttractionValue(0, 2, 1.0f),
                new MinimalAttractionValue(1, 2, 1.0f)
        };
        Vector<SequenceCluster> clusters = ClusterDetection.getConvex(clique, 0.5f, 3, n, 1);
        assertNotNull(clusters);
        assertFalse(clusters.isEmpty(), "Convex clustering must detect tight cluster without 32-bit int overflow at N=50000");
        assertEquals(3, clusters.get(0).members.length);
    }

    @Test
    public void testNetworkClusteringUndirectedSymmetryAndLargeNOffset() {
        // Triangle 0-1, 0-2, 1-2 stored canonically with query < hit.
        // Previously node 0 had links == null because edges were only added to hit.links!
        MinimalAttractionValue[] edges = new MinimalAttractionValue[] {
                new MinimalAttractionValue(0, 1, 0.9f),
                new MinimalAttractionValue(0, 2, 0.9f),
                new MinimalAttractionValue(1, 2, 0.9f)
        };
        Vector<SequenceCluster> netClusters = ClusterDetection.getnetwork(edges, 2, true, true, 3, 20);
        assertEquals(1, netClusters.size(), "All 3 nodes of the undirected triangle must form 1 cluster");
        assertEquals(3, netClusters.get(0).members.length);

        // Also test globalaverage=true with seqnum = 50000 (> 46341, where seqnum*seqnum previously overflowed 32-bit int)
        Vector<SequenceCluster> largeNClusters = ClusterDetection.getnetwork(edges, 2, true, true, 50000, 10);
        assertEquals(1, largeNClusters.size());
        assertEquals(3, largeNClusters.get(0).members.length);
    }

    @Test
    public void testParallelMoveOnlySelectedDeterminismAndParity() {
        for (boolean is2d : new boolean[] { false, true }) {
            for (boolean weighted : new boolean[] { false, true }) {
                ClusterData d1 = BenchmarkRunner.createSyntheticDataset(120, 10, is2d, 1, 4242L);
                ClusterData d4 = BenchmarkRunner.createSyntheticDataset(120, 10, is2d, 4, 4242L);

                if (weighted) {
                    float[] w = new float[120];
                    for (int i = 0; i < 120; i++) {
                        w[i] = 0.5f + (i % 5) * 0.25f;
                    }
                    d1.weights = w.clone();
                    d4.weights = w.clone();
                }

                int[] selected = new int[30];
                for (int k = 0; k < 30; k++) {
                    selected[k] = k * 4;
                }
                d1.selectedSequencesIndices = selected.clone();
                d1.selectedSequencesIndicesStableCopy = selected.clone();
                d4.selectedSequencesIndices = selected.clone();
                d4.selectedSequencesIndicesStableCopy = selected.clone();

                float[][] initial = new float[120][3];
                for (int i = 0; i < 120; i++) {
                    System.arraycopy(d1.positions[i], 0, initial[i], 0, 3);
                }

                for (int r = 0; r < 10; r++) {
                    d1.rounds++;
                    ClusterMethods.iterateOneRound(d1, true);
                    d4.rounds++;
                    ClusterMethods.iterateOneRound(d4, true);
                }

                assertEquals(0.0f, BenchmarkRunner.maxAbsDiff(d1.positions, d4.positions), 1e-6f,
                        "cpu=1 and cpu=4 moveOnlySelected must match in " + (is2d ? "2D" : "3D"));

                boolean[] selMask = new boolean[120];
                for (int idx : selected) {
                    selMask[idx] = true;
                }
                for (int i = 0; i < 120; i++) {
                    if (!selMask[i]) {
                        assertArrayEquals(initial[i], d4.positions[i], 0.0f,
                                "Unselected node " + i + " must remain stationary");
                    }
                }
            }
        }
    }

    @Test
    public void testDefaultRepfactorAndComplexAttHeadlessSync() throws Exception {
        ClusterDataLoadHelper helper = new ClusterDataLoadHelper();
        assertEquals(0.5f, helper.repfactor, 1e-6f);

        File clansFile = tempDir.resolve("simple_att.clans").toFile();
        String content = String.join("\n",
                "sequences=2",
                "<param>",
                "complexatt=false",
                "</param>",
                "<seq>",
                ">s1",
                "AAAA",
                ">s2",
                "CCCC",
                "</seq>",
                "<pos>",
                "0 0.0 0.0 0.0",
                "1 1.0 1.0 0.0",
                "</pos>",
                "<hsp>",
                "0 1: 1e-10 1e-20",
                "</hsp>",
                "");
        Files.writeString(clansFile.toPath(), content, StandardCharsets.UTF_8);

        ClusterData data = newEmptyClusterData(clansFile.getAbsolutePath(), 1);
        data.load_clans_file(clansFile.getAbsolutePath());
        assertFalse(data.complexatt);
        assertTrue(data.attvalsimple, "attvalsimple must be synced to !complexatt when loading a .clans file");
    }

    @Test
    public void testSelectedSubsetRemapsHspAndAttractionIndicesToNewRange() {
        int[] selected = new int[] { 5, 9, 12 };
        MinimalHsp[] hsps = new MinimalHsp[] {
                new MinimalHsp(0, 5, 1e-10),
                new MinimalHsp(5, 12, 1e-20),
                new MinimalHsp(12, 9, 1e-30),
                new MinimalHsp(9, 14, 1e-15)
        };
        MinimalHsp[] subsetHsps = clans.model.SelectedSubsetHandling.get_blasthits(hsps, selected);
        assertEquals(2, subsetHsps.length);
        assertEquals(0, subsetHsps[0].query);
        assertEquals(2, subsetHsps[0].hit);
        assertEquals(2, subsetHsps[1].query);
        assertEquals(1, subsetHsps[1].hit);
        // Verify original parent HSP objects were not mutated
        assertEquals(5, hsps[1].query);
        assertEquals(12, hsps[1].hit);

        MinimalAttractionValue[] atts = new MinimalAttractionValue[] {
                new MinimalAttractionValue(1, 5, 0.5f),
                new MinimalAttractionValue(5, 9, 0.8f),
                new MinimalAttractionValue(9, 12, 0.9f)
        };
        MinimalAttractionValue[] subsetAtts = clans.model.SelectedSubsetHandling.get_myattvals(atts, selected);
        assertEquals(2, subsetAtts.length);
        assertEquals(0, subsetAtts[0].query);
        assertEquals(1, subsetAtts[0].hit);
        assertEquals(1, subsetAtts[1].query);
        assertEquals(2, subsetAtts[1].hit);
    }

    @Test
    public void testCpuExponentParityAgainstNaiveMathPow() {
        int n = 48;
        int[][] pairs = {
                { 1, 1 }, { 2, 1 }, { 3, 1 },
                { 1, 2 }, { 1, 3 },
                { 2, 2 }, { 3, 3 },
                { 2, 3 }, { 3, 2 },
                { 4, 4 }
        };
        for (boolean is2d : new boolean[] { false, true }) {
            for (boolean weighted : new boolean[] { false, true }) {
                for (int[] pair : pairs) {
                    int attPow = pair[0];
                    int repPow = pair[1];
                    ClusterData ref = BenchmarkRunner.createSyntheticDataset(n, 8, is2d, 1, 777L);
                    ClusterData opt = BenchmarkRunner.createSyntheticDataset(n, 8, is2d, 4, 777L);
                    // Include a negative attraction edge to exercise the reciprocal path
                    if (ref.attractionValues.length > 0) {
                        ref.attractionValues[0].att = -0.25f;
                        opt.attractionValues[0].att = -0.25f;
                    }
                    if (weighted) {
                        float[] w = new float[n];
                        for (int i = 0; i < n; i++) {
                            w[i] = 0.6f + (i % 5) * 0.2f;
                        }
                        ref.weights = w.clone();
                        opt.weights = w.clone();
                    }
                    ref.attvalpow = attPow;
                    ref.repvalpow = repPow;
                    opt.attvalpow = attPow;
                    opt.repvalpow = repPow;

                    for (int r = 0; r < 6; r++) {
                        ref.rounds++;
                        iterateNaiveReferenceRound(ref);
                        opt.rounds++;
                        ClusterMethods.iterateOneRound(opt, false);
                    }

                    float maxDiff = BenchmarkRunner.maxAbsDiff(ref.positions, opt.positions);
                    assertTrue(maxDiff < 1e-4f,
                            String.format("CPU parity mismatch for att=%d rep=%d %s weighted=%s: maxDiff=%.3e",
                                    attPow, repPow, is2d ? "2D" : "3D", weighted, maxDiff));
                }
            }
        }
    }

    @Test
    public void testAllFiveLayoutEnginesCpuDeterminismAndFiniteConvergence() {
        for (LayoutEngineType engine : LayoutEngineType.values()) {
            for (boolean is2d : new boolean[] { false, true }) {
                ClusterData single = BenchmarkRunner.createSyntheticDataset(160, 12, is2d, 1, 7777L);
                ClusterData multi = BenchmarkRunner.createSyntheticDataset(160, 12, is2d, 4, 7777L);
                single.maxmove = 0.01f;
                multi.maxmove = 0.01f;
                float[][] startPos = new float[single.elements][3];
                for (int i = 0; i < single.elements; i++) {
                    System.arraycopy(single.positions[i], 0, startPos[i], 0, 3);
                }

                single.frEngine = new FruchtermanReingoldEngine();
                single.frEngine.setLayoutEngine(engine);
                single.frEngine.setUseGpu(false);
                single.layoutEngine = engine;

                multi.frEngine = new FruchtermanReingoldEngine();
                multi.frEngine.setLayoutEngine(engine);
                multi.frEngine.setUseGpu(false);
                multi.layoutEngine = engine;

                BenchmarkRunner.runRoundsBatch(single, 15, 7777L);
                BenchmarkRunner.runRoundsBatch(multi, 15, 7777L);

                float moved = BenchmarkRunner.maxAbsDiff(startPos, single.positions);
                assertTrue(moved > 1e-5f,
                        "Expected non-zero movement for engine=" + engine + " is2d=" + is2d);

                for (int i = 0; i < single.elements; i++) {
                    for (int d = 0; d < 3; d++) {
                        assertTrue(Float.isFinite(single.positions[i][d]),
                                "Non-finite coordinate (cpu=1) for " + engine + " is2d=" + is2d);
                        assertTrue(Float.isFinite(multi.positions[i][d]),
                                "Non-finite coordinate (cpu=4) for " + engine + " is2d=" + is2d);
                    }
                    if (is2d) {
                        assertEquals(0.0f, single.positions[i][2], 0.0f);
                        assertEquals(0.0f, multi.positions[i][2], 0.0f);
                    }
                }

                float diff = BenchmarkRunner.maxAbsDiff(single.positions, multi.positions);
                assertTrue(diff < 1e-4f,
                        String.format("CPU 1t vs 4t mismatch for engine=%s is2d=%s: maxDiff=%.3e",
                                engine, is2d, diff));
            }
        }
    }

    private static void iterateNaiveReferenceRound(ClusterData data) {
        int n = data.elements;
        boolean is2d = data.cluster2d;
        float[] weights = data.weights;
        double[] fx = new double[n];
        double[] fy = new double[n];
        double[] fz = new double[n];

        for (int i = 0; i < n; i++) {
            double wi = (weights != null) ? weights[i] : 1.0;
            double xi = data.positions[i][0];
            double yi = data.positions[i][1];
            double zi = is2d ? 0.0 : data.positions[i][2];
            fx[i] -= xi * data.minattract * wi;
            fy[i] -= yi * data.minattract * wi;
            if (!is2d) {
                fz[i] -= zi * data.minattract * wi;
            }
            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                double wj = (weights != null) ? weights[j] : 1.0;
                double dx = data.positions[j][0] - xi;
                double dy = data.positions[j][1] - yi;
                double dz = is2d ? 0.0 : (data.positions[j][2] - zi);
                double dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
                if (dist > 0.0) {
                    double totalmove = data.repfactor / Math.pow(dist, data.repvalpow);
                    fx[i] += (-dx / dist) * totalmove * wj;
                    fy[i] += (-dy / dist) * totalmove * wj;
                    if (!is2d) {
                        fz[i] += (-dz / dist) * totalmove * wj;
                    }
                }
            }
        }

        for (MinimalAttractionValue e : data.attractionValues) {
            int q = e.query;
            int h = e.hit;
            double a = e.att;
            double wq = (weights != null) ? weights[q] : 1.0;
            double wh = (weights != null) ? weights[h] : 1.0;
            double dx = data.positions[h][0] - data.positions[q][0];
            double dy = data.positions[h][1] - data.positions[q][1];
            double dz = is2d ? 0.0 : (data.positions[h][2] - data.positions[q][2]);
            double dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
            if (dist == 0.0) continue;
            double totalmove = a * data.attfactor * Math.pow(dist, data.attvalpow);
            if (a < 0.0) totalmove = -1.0 / totalmove;
            double ux = (dx / dist) * totalmove;
            double uy = (dy / dist) * totalmove;
            double uz = (dz / dist) * totalmove;
            fx[q] += ux * wh;
            fy[q] += uy * wh;
            if (!is2d) fz[q] += uz * wh;
            fx[h] -= ux * wq;
            fy[h] -= uy * wq;
            if (!is2d) fz[h] -= uz * wq;
        }

        data.currcool *= data.cooling;
        double invN = 1.0 / n;
        double multdamp = 1.0f - data.dampening;
        for (int i = 0; i < n; i++) {
            double vx = fx[i] * invN;
            double vy = fy[i] * invN;
            double vz = is2d ? 0.0 : (fz[i] * invN);
            double norm = Math.sqrt(vx * vx + vy * vy + vz * vz);
            if (norm > data.maxmove) {
                double s = data.maxmove / norm;
                vx *= s;
                vy *= s;
                vz *= s;
            }
            float fvx = (float) vx;
            float fvy = (float) vy;
            float fvz = is2d ? 0.0f : (float) vz;
            float sx = data.movements[i][0] * (float) multdamp + fvx;
            float sy = data.movements[i][1] * (float) multdamp + fvy;
            float sz = data.movements[i][2] * (float) multdamp + fvz;
            data.positions[i][0] += (float) (data.currcool * sx);
            data.positions[i][1] += (float) (data.currcool * sy);
            if (!is2d) {
                data.positions[i][2] += (float) (data.currcool * sz);
            }
            data.movements[i][0] = fvx;
            data.movements[i][1] = fvy;
            data.movements[i][2] = fvz;
        }
    }
}
