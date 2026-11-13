package clans;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;

import clans.io.BlastTempFiles;
import clans.io.BlastVersion2;
import clans.model.proteins.MinimalHsp;

/**
 * Unit tests for CLI defaults/flags, BLAST cache file derivation, About text, and sequence-addition hit merging.
 */
public class CliAndBlastUnitTest {

    @AfterEach
    public void resetMainState() {
        Main.resetDefaults();
    }

    @Test
    public void defaultsUseBlastPlusMtMode1AndFixMomentumTrue() {
        Main.resetDefaults();
        Main.resolveDerivedDefaults();

        assertTrue(Main.fixMomentum, "fixMomentum should default to true");
        assertEquals(1, Main.mtMode, "mt_mode should default to 1 (split by queries)");
        assertFalse(Main.useLegacyBlast, "BLAST+ should be used by default");
        assertEquals("blastp ", Main.blastpath);
        assertEquals("makeblastdb -dbtype prot", Main.formatdbpath);
        assertEquals("tmpblasthsp_stdin.txt", Main.saveblastname);
    }

    @Test
    public void blastpgpFlagSwitchesToLegacyBlastAndFormatdbAndSupportsOptOut() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-blastpgp", "-infile", "/data/test/kinases.fasta" }));
        Main.resolveDerivedDefaults();

        assertTrue(Main.useLegacyBlast);
        assertEquals("blastpgp", Main.blastpath);
        assertEquals("formatdb -p T", Main.formatdbpath);
        assertEquals("tmpblasthsp_kinases.txt", Main.saveblastname);

        // Explicit -blastpgp F reverts to BLAST+
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] { "-blastpgp", "F", "-mt_mode", "2" }));
        Main.resolveDerivedDefaults();
        assertFalse(Main.useLegacyBlast);
        assertEquals("blastp ", Main.blastpath);
        assertEquals("makeblastdb -dbtype prot", Main.formatdbpath);
        assertEquals(2, Main.mtMode);
    }

    @Test
    public void cliParsingValidatesMtModeFixMomentumTmpblasthspAndMaxEnrichSeqs() {
        Main.resetDefaults();
        assertTrue(Main.parse_arguments(new String[] {
                "-fixmomentum", "F",
                "-mt_mode", "0",
                "-tmpblasthsp", "/tmp/custom_cache.txt",
                "-maxenrichseqsnum", "42",
                "-gatherseqseval", "1e-12"
        }));
        Main.resolveDerivedDefaults();

        assertFalse(Main.fixMomentum);
        assertEquals(0, Main.mtMode);
        assertEquals("/tmp/custom_cache.txt", Main.saveblastname);
        assertEquals(42, Main.maxenrichseqsnum);
        assertEquals(1e-12, Main.gatherseqseval, 1e-20);

        Main.resetDefaults();
        assertFalse(Main.parse_arguments(new String[] { "-mt_mode", "3" }), "Out-of-range mt_mode should fail");
    }

    @Test
    public void tmpblasthspNameDerivedCleanlyForSingleAndAddSeqProjects() {
        assertEquals("tmpblasthsp_my_proteins.txt",
                BlastTempFiles.defaultSaveBlastName("/home/user/my proteins.fasta", "", ""));
        assertEquals("tmpblasthsp_base+extra.txt",
                BlastTempFiles.defaultSaveBlastName("stdin", "dir/base.clans", "dir2/extra.fa"));

        String p1 = BlastTempFiles.newRunPrefix();
        String p2 = BlastTempFiles.newRunPrefix();
        assertNotEquals(p1, p2);
    }

    @Test
    public void mergeAddedSequenceHitsPreservesAllOldHitsAndMirrorsOneWayWithoutDuplicates() {
        // Test case where oldHits.length (5) > readelements (3), which crashed original Blast.java
        MinimalHsp[] oldHits = {
                new MinimalHsp(0, 1, 1e-10),
                new MinimalHsp(1, 0, 1e-10),
                new MinimalHsp(0, 2, 1e-8),
                new MinimalHsp(2, 0, 1e-8),
                new MinimalHsp(1, 2, 1e-6)
        };
        MinimalHsp[] newHits = {
                new MinimalHsp(3, 1, 1e-12), // new -> old
                new MinimalHsp(3, 4, 1e-15), // new -> new
                new MinimalHsp(4, 3, 1e-15)  // new -> new
        };

        // exhaustive == 0 mirrors new->old into old->new
        MinimalHsp[] mergedOneWay = BlastVersion2.mergeAddedSequenceHits(oldHits, newHits, 3, true);
        assertEquals(9, mergedOneWay.length);

        // exhaustive == 1 keeps only explicit hits touching new sequences without extra mirroring
        MinimalHsp[] mergedBackval = BlastVersion2.mergeAddedSequenceHits(oldHits, newHits, 3, false);
        assertEquals(8, mergedBackval.length);
    }

    @Test
    public void helpTextAndAboutTextContainRequiredDetails() {
        String help = Main.buildUsageHelpText();
        assertTrue(help.contains("-help"));
        assertTrue(help.contains("-fixmomentum"));
        assertTrue(help.contains("-blastpgp"));
        assertTrue(help.contains("-mt_mode"));
        assertTrue(help.contains("-tmpblasthsp"));

        String about = clans.gui.WindowAbout.buildAboutText();
        assertTrue(about.contains(clans.gui.WindowAbout.LAST_MODIFIED_DATE));
        assertTrue(about.contains("BLAST+"));
        assertTrue(about.contains("Fruchterman-Reingold"));
    }
}
