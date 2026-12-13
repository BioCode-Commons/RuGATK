package org.biocodecommons.rugatk.io;

import htsjdk.samtools.SAMSequenceDictionary;
import java.io.BufferedOutputStream;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalIntervalArgumentCollection;
import org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalTextOutputArgumentCollection;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.utils.IntervalUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;

/** GATK interval traversal and optional text output used by CountBasesInReference. */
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
        throw new IllegalArgumentException("invalid reference input operation");
    }
}
