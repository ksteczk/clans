package clans.algorithms.fruchtermanreingold;

import java.util.Locale;

/**
 * Interactive graph layout engines supported identically by both the multi-threaded CPU
 * and CUDA GPU backends.
 */
public enum LayoutEngineType {

    FRUCHTERMAN_REINGOLD(
            0,
            "F-R",
            "Fruchterman-Reingold (Classic)",
            "Classic spring-electrical layout preserving continuous evolutionary bridges"),
    FORCE_ATLAS_2(
            1,
            "FA2 / LinLog",
            "ForceAtlas2 / LinLog",
            "Logarithmic attraction + degree-weighted repulsion; separates modular clusters and tames multi-domain hubs"),
    GRAPH_UMAP(
            2,
            "UMAP",
            "Graph-UMAP (Negative Sampling)",
            "Sharp island separation with O(N+E) negative-sampled repulsion; fast on very large graphs"),
    GRAPH_TSNE(
            3,
            "t-SNE",
            "Graph t-SNE (Heavy-Tailed)",
            "Self-normalized Student-t/Cauchy repulsion acting as a magnifying glass on dense superfamilies"),
    GRAPH_ANCHORMAP(
            4,
            "AnchorMap",
            "Graph-AnchorMap (Landmark-Guided)",
            "t-SNE local neighborhood forces + movable geodesic landmark anchors preserving global superfamily geometry");

    private final int id;
    private final String shortLabel;
    private final String displayName;
    private final String description;

    LayoutEngineType(int id, String shortLabel, String displayName, String description) {
        this.id = id;
        this.shortLabel = shortLabel;
        this.displayName = displayName;
        this.description = description;
    }

    public int getId() {
        return id;
    }

    public String getShortLabel() {
        return shortLabel;
    }

    public String getDisplayName() {
        return displayName;
    }

    public String getDescription() {
        return description;
    }

    public static LayoutEngineType fromId(int id) {
        for (LayoutEngineType t : values()) {
            if (t.id == id) {
                return t;
            }
        }
        return FRUCHTERMAN_REINGOLD;
    }

    public static LayoutEngineType parseCliName(String raw) {
        if (raw == null) {
            return null;
        }
        String norm = raw.trim().toLowerCase(Locale.ROOT);
        if (norm.equals("fr") || norm.equals("f-r") || norm.equals("fruchterman") || norm.equals("fruchterman-reingold")) {
            return FRUCHTERMAN_REINGOLD;
        }
        if (norm.equals("fa2") || norm.equals("linlog") || norm.equals("forceatlas2") || norm.equals("fa2-linlog")) {
            return FORCE_ATLAS_2;
        }
        if (norm.equals("umap") || norm.equals("graph-umap")) {
            return GRAPH_UMAP;
        }
        if (norm.equals("tsne") || norm.equals("t-sne") || norm.equals("graph-tsne")) {
            return GRAPH_TSNE;
        }
        if (norm.equals("anchormap") || norm.equals("anchor") || norm.equals("graph-anchormap")) {
            return GRAPH_ANCHORMAP;
        }
        return null;
    }
}
