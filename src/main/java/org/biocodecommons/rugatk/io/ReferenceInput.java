package org.biocodecommons.rugatk.io;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import java.io.BufferedOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;

/** Dictionary mode emits name and length in HTSJDK order. Slices mode emits the exact concatenated
 *  raw bases for the ordered contig/start/end triples. Coordinates are one-based inclusive. */
public final class ReferenceInput {
    public static void main(String[] args) throws Exception {
        if (args.length < 2) throw new IllegalArgumentException("expected FASTA path and operation");
        try (ReferenceSequenceFile reference = ReferenceSequenceFileFactory.getReferenceSequenceFile(Path.of(args[0]));
             BufferedOutputStream out = new BufferedOutputStream(System.out)) {
            if (!reference.isIndexed()) throw new IllegalArgumentException("FASTA input must have an index");
            if (args[1].equals("dictionary") && args.length == 2) {
                SAMSequenceDictionary dict = reference.getSequenceDictionary();
                if (dict == null || dict.isEmpty()) throw new IllegalArgumentException("FASTA input must have a dictionary");
                for (SAMSequenceRecord sequence : dict.getSequences()) {
                    String entry = sequence.getSequenceName() + "\t" + sequence.getSequenceLength() + "\n";
                    out.write(entry.getBytes(StandardCharsets.UTF_8));
                }
            } else if (args[1].equals("slices") && (args.length - 2) % 3 == 0) {
                for (int i = 2; i < args.length; i += 3) {
                    long start = Long.parseLong(args[i + 1]);
                    long end = Long.parseLong(args[i + 2]);
                    byte[] bases = reference.getSubsequenceAt(args[i], start, end).getBases();
                    if (bases.length != end - start + 1) throw new IllegalStateException("truncated HTSJDK reference slice");
                    out.write(bases);
                }
            } else throw new IllegalArgumentException("invalid reference input operation");
        }
    }
}
