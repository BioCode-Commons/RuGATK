package org.broadinstitute.hellbender.utils.pairhmm;

import java.nio.charset.StandardCharsets;

import java.util.HexFormat;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import htsjdk.samtools.*;
import htsjdk.samtools.reference.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.LikelihoodEngineArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.StandardPairHMMInputScoreImputator;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanOracle;

/** Emits deterministic test vectors from the unmodified GATK 4.7.0.0 local jar.
 * Compile in this package to reach the same scoring method as PairHMMUnitTest.
 */
public class PairHMMOracle {
    private static double score(String hap, String read, byte[][] quality, boolean exact, boolean tristate) {
        Log10PairHMM hmm = new Log10PairHMM(exact);
        hmm.initialize(read.length(), hap.length());
        if (!tristate) hmm.doNotUseTristateCorrection();
        return hmm.computeReadLikelihoodGivenHaplotypeLog10(
            hap.getBytes(StandardCharsets.US_ASCII), read.getBytes(StandardCharsets.US_ASCII),
            quality[0], quality[1], quality[2], quality[3], true, null);
    }

    private static void emit(PrintWriter out, String hap, String read, byte[][] quality) {
        StringBuilder row = new StringBuilder(hap).append('\t').append(read);
        for (byte[] q : quality) row.append('\t').append(HexFormat.of().formatHex(q));
        for (boolean exact : new boolean[]{true, false}) {
            for (boolean tristate : new boolean[]{true, false}) {
                long bits = Double.doubleToRawLongBits(score(hap, read, quality, exact, tristate));
                row.append('\t').append(HexFormat.of().toHexDigits(bits));
            }
        }
        out.println(row);
    }

    private record ReferenceRegion(String sequenceName, String contig, long start, long end) {
        static ReferenceRegion from(FastaSequenceIndexEntry entry) {
            String name = entry.getContig();
            Matcher m = Pattern.compile("(.+):([0-9]+)-([0-9]+)").matcher(name);
            if (!m.matches()) return new ReferenceRegion(name, name, 1, entry.getSize());
            long start = Long.parseLong(m.group(2)), end = Long.parseLong(m.group(3));
            if (end - start + 1 != entry.getSize()) throw new IllegalArgumentException("FASTA slice length conflicts with " + name);
            return new ReferenceRegion(name, m.group(1), start, end);
        }
    }

    /** Outputs only to the scratch directory supplied by the comparison driver. */
    public static void main(String[] args) throws Exception {
        Path reads = Path.of(args[0]), fasta = Path.of(args[1]), destination = Path.of(args[2]);
        int limit = Integer.parseInt(args[3]);
        Path indexPath = Path.of(fasta + ".fai");
        FastaSequenceIndex index = Files.exists(indexPath) ? new FastaSequenceIndex(indexPath)
                : FastaSequenceIndexCreator.buildFromFasta(fasta);
        List<ReferenceRegion> regions = new ArrayList<>();
        for (FastaSequenceIndexEntry entry : index) regions.add(ReferenceRegion.from(entry));
        int gcp = new LikelihoodEngineArgumentCollection().gcpHMM;
        var imputator = StandardPairHMMInputScoreImputator.newInstance((byte) gcp);
        int accepted = 0, withBI = 0, withBD = 0, reverse = 0, nonExact = 0;
        try (var reference = new IndexedFastaSequenceFile(fasta, index);
             var reader = SamReaderFactory.makeDefault().referenceSequence(fasta).open(reads);
             var pairOut = new PrintWriter(Files.newBufferedWriter(destination.resolve("pairhmm.tsv")));
             var swOut = new PrintWriter(Files.newBufferedWriter(destination.resolve("smithwaterman.tsv")))) {
            for (SAMRecord record : reader) {
                if (record.getReadUnmappedFlag() || record.isSecondaryOrSupplementary()
                        || record.getBaseQualities().length != record.getReadLength()
                        || record.getReadLength() == 0 || record.getCigar().containsOperator(CigarOperator.N)) continue;
                long start = record.getAlignmentStart(), end = record.getAlignmentEnd();
                if (end < start) continue;
                for (ReferenceRegion region : regions) {
                    if (!region.contig.equals(record.getReferenceName()) || start < region.start || end > region.end) continue;
                    byte[] hap = reference.getSubsequenceAt(region.sequenceName, start - region.start + 1, end - region.start + 1).getBases();
                    var read = new SAMRecordToGATKReadAdapter(record);
                    var imputed = imputator.impute(read);
                    byte[][] quality = {record.getBaseQualities(), imputed.insOpenPenalties(), imputed.delOpenPenalties(), imputed.gapContinuationPenalties()};
                    String refBases = new String(hap, StandardCharsets.US_ASCII).toUpperCase(java.util.Locale.ROOT);
                    String readBases = record.getReadString();
                    emit(pairOut, refBases, readBases, quality);
                    SmithWatermanOracle.emitRealRead(swOut, refBases, readBases);
                    accepted++;
                    if (record.hasAttribute("BI")) withBI++;
                    if (record.hasAttribute("BD")) withBD++;
                    if (record.getReadNegativeStrandFlag()) reverse++;
                    if (!refBases.equals(readBases)) nonExact++;
                    break;
                }
                if (accepted == limit) break;
            }
            if (pairOut.checkError() || swOut.checkError()) throw new java.io.IOException("could not write oracle output");
        }
        if (accepted == 0) throw new IllegalArgumentException("no mapped primary reads overlap complete reference windows with SEQ/QUAL");
        System.out.printf("Observed reads %d; reverse strand %d; different from reference %d; present BI/BD tags %d/%d; standard GCP %d%n",
            accepted, reverse, nonExact, withBI, withBD, gcp);
    }
}
