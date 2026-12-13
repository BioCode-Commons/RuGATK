package org.biocodecommons.rugatk.io;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import org.apache.commons.math3.util.CombinatoricsUtils;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator;
import org.broadinstitute.hellbender.utils.IndexRange;
import org.broadinstitute.hellbender.utils.MathUtils;

/** Persistent arithmetic adapter to GATK 4.7.0.0 and its Commons Math dependency. */
public final class GenotypeMath {
    private static long evaluate(String line) {
        String[] fields = line.split(" ");
        int[] args = new int[fields.length - 1];
        for (int i = 0; i < args.length; i++) args[i] = Integer.parseInt(fields[i + 1]);
        return switch (fields[0]) {
            case "first" -> GenotypeIndexCalculator.indexOfFirstGenotypeWithAllele(args[0], args[1]);
            case "count" -> GenotypeIndexCalculator.genotypeCount(args[0], args[1]);
            case "alleles" -> GenotypeIndexCalculator.allelesToIndex(args);
            case "counts" -> GenotypeIndexCalculator.alleleCountsToIndex(args);
            case "log" -> {
                // GenotypeAlleleCounts.log10CombinationCount uses these methods in this order.
                // args[0] is the ploidy, followed by present-allele multiplicities in rank order.
                double value = MathUtils.logToLog10(CombinatoricsUtils.factorialLog(args[0])
                        - new IndexRange(1, args.length).sum(i -> CombinatoricsUtils.factorialLog(args[i])));
                yield Double.doubleToRawLongBits(value);
            }
            default -> throw new IllegalArgumentException("unknown genotype math operation");
        };
    }

    public static void main(String[] args) throws Exception {
        try (BufferedReader in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
             BufferedWriter out = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8))) {
            String line;
            while ((line = in.readLine()) != null) {
                String response;
                try {
                    response = "OK " + evaluate(line);
                } catch (RuntimeException e) {
                    response = "ERR " + e.toString().replace('\n', ' ').replace('\r', ' ');
                }
                out.write(response);
                out.newLine();
                out.flush();
            }
        }
    }
}
