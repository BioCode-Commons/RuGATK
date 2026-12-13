package org.biocodecommons.rugatk.io;

import htsjdk.samtools.reference.FastaReferenceWriter;
import htsjdk.samtools.reference.FastaReferenceWriterBuilder;
import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;

/** Write the three staged output files with the same HTSJDK writer used by GATK.
 * Each record on stdin contains the UTF-8 interval description and the transformed bases,
 * each prefixed by its byte length as a big-endian int. */
public final class ReferenceOutput {
    public static void main(String[] args) throws IOException {
        if (args.length != 5) throw new IllegalArgumentException("expected FASTA, FAI, dictionary, width and count");
        int width = Integer.parseInt(args[3]);
        int count = Integer.parseInt(args[4]);
        if (count < 1) throw new IllegalArgumentException("expected at least one FASTA sequence");
        try (DataInputStream input = new DataInputStream(new BufferedInputStream(System.in));
             FastaReferenceWriter writer = new FastaReferenceWriterBuilder()
                     .setFastaFile(Path.of(args[0]))
                     .setIndexFile(Path.of(args[1]))
                     .setDictFile(Path.of(args[2]))
                     .setBasesPerLine(width)
                     .build()) {
            for (int i = 0; i < count; i++) {
                String description = new String(readField(input), StandardCharsets.UTF_8);
                writer.appendSequence(Integer.toString(i + 1), description, width, readField(input));
            }
            if (input.read() != -1) throw new IOException("extra FASTA writer input");
        }
    }

    private static byte[] readField(DataInputStream input) throws IOException {
        int length = input.readInt();
        if (length <= 0) throw new IOException("expected nonempty FASTA writer field");
        byte[] result = new byte[length];
        input.readFully(result);
        return result;
    }
}
