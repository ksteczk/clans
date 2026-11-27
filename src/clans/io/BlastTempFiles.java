package clans.io;

import java.io.File;
import java.util.concurrent.atomic.AtomicLong;

/**
 * Naming and cleanup utilities for BLAST cache files ({@code tmpblasthsp_*.txt}) and
 * process-isolated temporary files so concurrent CLANS runs in the same directory do not collide.
 */
public final class BlastTempFiles {

    private static final AtomicLong RUN_SEQUENCE = new AtomicLong(0);

    private static final String[] DB_EXTENSIONS = {
            "", ".psd", ".phr", ".pin", ".pnd", ".pni", ".psi", ".psq",
            ".pdb", ".pjs", ".pos", ".pot", ".ptf", ".pto", ".pog"
    };

    private BlastTempFiles() {
    }

    /**
     * Derives the default BLAST cache file path from input file names so independent projects
     * in the same working directory do not overwrite or cross-contaminate {@code tmpblasthsp} caches.
     */
    public static String defaultSaveBlastName(String infilename, String olddata, String newseqs) {
        if (olddata != null && !olddata.isEmpty() && newseqs != null && !newseqs.isEmpty()) {
            return "tmpblasthsp_" + sanitizeBaseName(olddata, "old")
                    + "+" + sanitizeBaseName(newseqs, "new") + ".txt";
        }
        if (infilename != null && !infilename.isEmpty()) {
            return "tmpblasthsp_" + sanitizeBaseName(infilename, "input") + ".txt";
        }
        return "tmpblasthsp.txt";
    }

    /**
     * Extracts filename without directory or final extension and replaces unsafe characters.
     */
    public static String sanitizeBaseName(String path, String fallback) {
        if (path == null || path.trim().isEmpty()) {
            return fallback;
        }
        String name = new File(path.trim()).getName();
        int dotIdx = name.lastIndexOf('.');
        if (dotIdx > 0) {
            name = name.substring(0, dotIdx);
        }
        String sanitized = name.replaceAll("[^A-Za-z0-9._-]", "_");
        return sanitized.isEmpty() ? fallback : sanitized;
    }

    /**
     * Returns a run-unique prefix for transient BLAST database, query, and XML output files.
     */
    public static String newRunPrefix() {
        long pid = 0L;
        try {
            String runtimeName = java.lang.management.ManagementFactory.getRuntimeMXBean().getName();
            int atIdx = runtimeName.indexOf('@');
            if (atIdx > 0) {
                pid = Long.parseLong(runtimeName.substring(0, atIdx));
            }
        } catch (RuntimeException ignored) {
            pid = 0L;
        }
        return ".clanstmp_" + pid + "_" + System.currentTimeMillis() + "_" + RUN_SEQUENCE.incrementAndGet();
    }

    public static boolean isLegacyBlastCommand(String blastpath) {
        if (blastpath == null) {
            return false;
        }
        String lower = blastpath.toLowerCase();
        return lower.contains("blastall") || lower.contains("blastpgp");
    }

    public static boolean isMakeBlastDbCommand(String formatdbpath) {
        if (formatdbpath == null) {
            return false;
        }
        return formatdbpath.toLowerCase().contains("makeblastdb");
    }

    public static void deleteQuietly(File file) {
        if (file != null && file.exists()) {
            file.delete();
        }
    }

    public static void deleteDatabaseFiles(String dbfilename) {
        if (dbfilename == null || dbfilename.isEmpty() || "___placeholder___".equals(dbfilename)) {
            return;
        }
        for (String ext : DB_EXTENSIONS) {
            deleteQuietly(new File(dbfilename + ext));
        }
        deleteQuietly(new File("formatdb.log"));
    }
}
