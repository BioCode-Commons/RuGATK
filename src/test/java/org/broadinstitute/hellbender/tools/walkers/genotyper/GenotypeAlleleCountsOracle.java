package org.broadinstitute.hellbender.tools.walkers.genotyper;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/** Submit each measured GT, and each existing PL position, to the released GATK jar. */
public final class GenotypeAlleleCountsOracle {
    private static String numbers(int[] values) {
        return Arrays.stream(values).mapToObj(Integer::toString).collect(Collectors.joining(","));
    }

    private static String names(List<Allele> alleles) {
        return alleles.stream().map(Allele::getDisplayString).collect(Collectors.joining(","));
    }

    private static void emit(String source, VariantContext vc, Genotype call, int[] gt, String kind, int index) {
        int alleleCount = vc.getNAlleles();
        int ploidy = call.getPloidy();
        int total = GenotypeIndexCalculator.genotypeCount(ploidy, alleleCount);
        GenotypeAlleleCounts g = GenotypeAlleleCounts.first(ploidy);
        g.increase(index);
        GenotypeAlleleCounts immutable = GenotypeAlleleCounts.first(ploidy);
        for (int i = 0; i < index; i++) {
            immutable = immutable.next();
        }
        int[] ranks = IntStream.range(0, alleleCount).map(g::alleleRankFor).toArray();
        int[] counts = IntStream.range(0, alleleCount).map(g::alleleCountFor).toArray();
        List<String> pairs = new ArrayList<>();
        g.forEachAlleleIndexAndCount((a, c) -> pairs.add(a + ":" + c));
        List<String> absent = new ArrayList<>();
        g.forEachAbsentAlleleIndex(a -> absent.add(Integer.toString(a)), alleleCount);
        List<Allele> expanded = g.asAlleleList(vc.getAlleles());
        int[] rawCounts = new int[g.distinctAlleleCount() * 2];
        for (int i = 0; i < g.distinctAlleleCount(); i++) {
            rawCounts[i * 2] = g.alleleIndexAt(i);
            rawCounts[i * 2 + 1] = g.alleleCountAt(i);
        }
        String key = source + ":" + vc.getContig() + ":" + vc.getStart() + ":" + call.getSampleName();
        System.out.println(String.join("\t", kind, key, names(vc.getAlleles()), numbers(gt),
            call.hasPL() ? numbers(call.getPL()) : ".", Integer.toString(index),
            call.hasPL() ? Integer.toString(call.getPL()[index]) : ".", Integer.toString(total),
            Integer.toString(g.index()), Integer.toString(g.ploidy()), Integer.toString(g.distinctAlleleCount()),
            g.toUnphasedGenotypeString(), numbers(ranks), numbers(counts), String.join(",", pairs),
            String.join(",", absent), names(expanded), Long.toHexString(Double.doubleToRawLongBits(g.log10CombinationCount())),
            Integer.toString(g.hashCode()), Boolean.toString(g.equals(immutable)),
            Integer.toString(g.compareTo(immutable)), Integer.toString(g.minimumAlleleIndex()),
            Integer.toString(g.maximumAlleleIndex()), Integer.toString(GenotypeIndexCalculator.alleleCountsToIndex(rawCounts)),
            Long.toHexString(Double.doubleToRawLongBits(g.sumOverAlleleIndicesAndCounts((a, c) -> (double)a * c)))));
    }

    public static void main(String[] files) {
        String version = org.broadinstitute.hellbender.Main.class.getPackage().getImplementationVersion();
        if (!"4.7.0.0".equals(version)) {
            throw new IllegalArgumentException("Expected GATK 4.7.0.0, found " + version);
        }
        for (String path : files) {
            File source = new File(path);
            try (VCFFileReader reader = new VCFFileReader(source, false)) {
                for (VariantContext vc : reader) {
                    for (Genotype call : vc.getGenotypes()) {
                        if (!call.isCalled() || call.getPloidy() == 0) { continue; }
                        int[] gt = call.getAlleles().stream().mapToInt(vc::getAlleleIndex).toArray();
                        if (Arrays.stream(gt).anyMatch(i -> i < 0)) { continue; }
                        emit(source.getName(), vc, call, gt, "GT", GenotypeIndexCalculator.allelesToIndex(gt));
                        if (call.hasPL()) {
                            int slots = GenotypeIndexCalculator.genotypeCount(call.getPloidy(), vc.getNAlleles());
                            if (slots != call.getPL().length) {
                                throw new IllegalArgumentException("PL length mismatch at " + vc.getStart());
                            }
                            for (int i = 0; i < slots; i++) {
                                emit(source.getName(), vc, call, gt, "PL", i);
                            }
                        }
                    }
                }
            }
        }
    }
}
