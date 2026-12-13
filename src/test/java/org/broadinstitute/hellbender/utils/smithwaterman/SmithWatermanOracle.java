package org.broadinstitute.hellbender.utils.smithwaterman;

import java.lang.reflect.Method;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;

import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;

public class SmithWatermanOracle {
    private static final SWOverhangStrategy[] STRATEGIES = {
        SWOverhangStrategy.SOFTCLIP, SWOverhangStrategy.IGNORE,
        SWOverhangStrategy.INDEL, SWOverhangStrategy.LEADING_INDEL
    };

    private static void emit(PrintWriter out, Method calculateMatrix, String ref, String alt, SWParameters p) throws Exception {
        byte[] reference = ref.getBytes(StandardCharsets.US_ASCII);
        byte[] alternate = alt.getBytes(StandardCharsets.US_ASCII);
        StringBuilder row = new StringBuilder(ref).append('\t').append(alt);
        int[] params = {p.getMatchValue(), p.getMismatchPenalty(), p.getGapOpenPenalty(), p.getGapExtendPenalty()};
        for (int value : params) row.append('\t').append(value);
        for (SWOverhangStrategy strategy : STRATEGIES) {
            SmithWatermanAlignment result = SmithWatermanJavaAligner.getInstance().align(reference, alternate, p, strategy);
            int h = reference.length;
            int w = alternate.length;
            int[][] scores = new int[h + 1][w + 1];
            calculateMatrix.invoke(null, reference, alternate, scores, new int[h + 1][w + 1], strategy, p);
            int best = scores[h][w];
            if (strategy != SWOverhangStrategy.INDEL) {
                for (int i = 1; i <= h; i++) best = Math.max(best, scores[i][w]);
                if (strategy != SWOverhangStrategy.LEADING_INDEL) {
                    for (int j = 1; j <= w; j++) best = Math.max(best, scores[h][j]);
                }
            }
            row.append('\t').append(result.getCigar()).append(',').append(result.getAlignmentOffset()).append(',').append(best);
        }
        out.println(row);
    }

    private static final SWParameters[] PRESETS = {
        SmithWatermanAlignmentConstants.ORIGINAL_DEFAULT, SmithWatermanAlignmentConstants.STANDARD_NGS,
        SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS, SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS
    };

    public static void emitRealRead(PrintWriter out, String reference, String read) throws Exception {
        Method matrix = SmithWatermanJavaAligner.class.getDeclaredMethod("calculateMatrix",
            byte[].class, byte[].class, int[][].class, int[][].class, SWOverhangStrategy.class, SWParameters.class);
        matrix.setAccessible(true);
        for (SWParameters p : PRESETS) emit(out, matrix, reference, read, p);
    }
}
