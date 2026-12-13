package org.broadinstitute.hellbender.utils.smithwaterman;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;

/** Optional replacement of the GATK 4.7.0.0 scalar SW entry point. */
public final class SmithWatermanJavaAligner implements SmithWatermanAligner {
    private static final CigarOperator[] OPERATORS = {
        CigarOperator.M, CigarOperator.I, CigarOperator.D, CigarOperator.S
    };
    private static final SmithWatermanJavaAligner INSTANCE = new SmithWatermanJavaAligner();

    private SmithWatermanJavaAligner() {
        System.load(Objects.requireNonNull(System.getProperty("gatk.rs.sw.library"),
                "supply the absolute Rust SW library path via -Dgatk.rs.sw.library"));
    }

    public static SmithWatermanJavaAligner getInstance() {
        return INSTANCE;
    }

    @Override
    public SmithWatermanAlignment align(byte[] reference, byte[] alternate, SWParameters parameters,
                                        SWOverhangStrategy strategy) {
        Objects.requireNonNull(reference);
        Objects.requireNonNull(alternate);
        int code = switch (strategy) {
            case SOFTCLIP -> 0;
            case IGNORE -> 1;
            case INDEL -> 2;
            case LEADING_INDEL -> 3;
        };
        int[] packed = alignNative(reference, alternate, parameters.getMatchValue(),
                parameters.getMismatchPenalty(), parameters.getGapOpenPenalty(),
                parameters.getGapExtendPenalty(), code);
        List<CigarElement> elements = new ArrayList<>((packed.length - 1) / 2);
        for (int i = 1; i < packed.length; i += 2) {
            elements.add(new CigarElement(packed[i], OPERATORS[packed[i + 1]]));
        }
        return new Result(new Cigar(elements), packed[0]);
    }

    @Override
    public void close() {
        if (Boolean.getBoolean("gatk.rs.sw.counts")) {
            System.err.printf("GATK_RS_SW_COUNTS softclip=%d ignore=%d indel=%d leading_indel=%d%n",
                    callsNative(0), callsNative(1), callsNative(2), callsNative(3));
        }
    }

    private record Result(Cigar getCigar, int getAlignmentOffset) implements SmithWatermanAlignment {}

    private static native int[] alignNative(byte[] reference, byte[] alternate, int matchValue,
            int mismatchPenalty, int gapOpenPenalty, int gapExtendPenalty, int strategy);
    private static native long callsNative(int strategy);
}
