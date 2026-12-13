package org.biocodecommons.rugatk.io;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import java.io.BufferedOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.Arrays;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalIntervalArgumentCollection;
import org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalTextOutputArgumentCollection;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.utils.IntervalUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;

/** Dictionary mode emits name and length in HTSJDK order. Slices mode emits the exact concatenated
 *  raw bases for the ordered contig/start/end triples. Coordinates are one-based inclusive. */
public final class ReferenceInput {
    private static void writeTraversalBases(String[] args) throws Exception {
        OptionalIntervalArgumentCollection options = new OptionalIntervalArgumentCollection();
        if (!new CommandLineArgumentParser(options).parseArguments(System.err, Arrays.copyOfRange(args, 2, args.length))) {
            throw new IllegalArgumentException("invalid reference interval arguments");
        }
        try (ReferenceDataSource reference = ReferenceDataSource.of(new GATKPath(args[0]).toPath());
             BufferedOutputStream out = new BufferedOutputStream(System.out)) {
            SAMSequenceDictionary dictionary = reference.getSequenceDictionary();
            var intervals = options.intervalsSpecified() ? options.getIntervals(dictionary)
                    : IntervalUtils.getAllIntervalsForReference(dictionary);
            for (SimpleInterval iv : intervals) {
                long start = iv.getStart();
                while (start <= iv.getEnd()) {
                    long end = Math.min(start + 65535L, iv.getEnd());
                    out.write(reference.queryAndPrefetch(iv.getContig(), start, end).getBases());
                    start = end + 1;
                }
            }
        }
    }

    public static void main(String[] args) throws Exception {
        if (args.length < 2) throw new IllegalArgumentException("expected FASTA path and operation");
        if (args[1].equals("write-counts") && args.length == 2) {
            OptionalTextOutputArgumentCollection output = new OptionalTextOutputArgumentCollection();
            if (!new CommandLineArgumentParser(output).parseArguments(System.err, new String[] {"-O", args[0]})) {
                throw new IllegalArgumentException("invalid text output");
            }
            output.print(new String(System.in.readAllBytes(), StandardCharsets.UTF_8));
            return;
        }
        if (args[1].equals("traverse-bases")) {
            writeTraversalBases(args);
            return;
        }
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
