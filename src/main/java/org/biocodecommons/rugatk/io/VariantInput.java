package org.biocodecommons.rugatk.io;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import htsjdk.variant.vcf.VCFHeaderVersion;
import java.io.BufferedWriter;
import java.io.OutputStreamWriter;
import java.lang.reflect.Array;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.StringJoiner;

/**
 * Stream HTSJDK objects as tab-separated records for native traversal.
 * The first line identifies the protocol. Remaining lines follow VCF 4 syntax, except that QUAL
 * is the exact Java string for getPhredScaledQual (including the missing value -10.0), FILTER
 * preserves iteration order, and an unavailable per-sample GT is '~'. Native output formatting,
 * counting, interval merging, genotype selection and consensus are performed in Rust.
 */
public final class VariantInput {
    private static String value(Object object) {
        if (object instanceof List<?> values) {
            StringJoiner result = new StringJoiner(",");
            for (Object element : values) result.add(value(element));
            return result.toString();
        }
        if (object.getClass().isArray()) {
            StringJoiner result = new StringJoiner(",");
            for (int i = 0; i < Array.getLength(object); ++i) result.add(value(Array.get(object, i)));
            return result.toString();
        }
        return object.toString();
    }

    private static String genotypeValue(VariantContext variant, Genotype genotype, String key) {
        if ("GT".equals(key)) {
            if (genotype == null || !genotype.isAvailable()) return "~";
            StringJoiner result = new StringJoiner(genotype.isPhased() ? "|" : "/");
            for (Allele allele : genotype.getAlleles()) {
                result.add(allele.isNoCall() ? "." : Integer.toString(variant.getAlleleIndex(allele)));
            }
            return result.toString();
        }
        if (genotype == null || !genotype.hasAnyAttribute(key)) return ".";
        Object attribute = genotype.getAnyAttribute(key);
        return attribute == null ? "." : value(attribute);
    }

    private static String record(VariantContext variant, VCFHeader header) {
        StringJoiner row = new StringJoiner("\t");
        row.add(variant.getContig()).add(Integer.toString(variant.getStart())).add(variant.getID());
        row.add(variant.getReference().getDisplayString());
        StringJoiner alternates = new StringJoiner(",").setEmptyValue(".");
        for (Allele allele : variant.getAlternateAlleles()) alternates.add(allele.getDisplayString());
        row.add(alternates.toString());
        row.add(Double.toString(variant.getPhredScaledQual()));
        row.add(!variant.filtersWereApplied() ? "." :
                variant.isFiltered() ? String.join(";", variant.getFilters()) : "PASS");
        StringJoiner info = new StringJoiner(";").setEmptyValue(".");
        for (Map.Entry<String, Object> field : variant.getAttributes().entrySet()) {
            if (Boolean.TRUE.equals(field.getValue())) info.add(field.getKey());
            else info.add(field.getKey() + "=" + value(field.getValue()));
        }
        row.add(info.toString());
        if (header.hasGenotypingData()) {
            List<String> keys = variant.calcVCFGenotypeKeys(header);
            if (keys.isEmpty()) keys = List.of("GT");
            row.add(String.join(":", keys));
            for (String sample : header.getGenotypeSamples()) {
                Genotype genotype = variant.getGenotype(sample);
                StringJoiner fields = new StringJoiner(":");
                for (String key : keys) fields.add(genotypeValue(variant, genotype, key));
                row.add(fields.toString());
            }
        }
        return row.toString();
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("expected VCF path and require-index flag");
        Path input = Path.of(args[0]);
        try (VCFFileReader reader = new VCFFileReader(input, Boolean.parseBoolean(args[1]));
             BufferedWriter out = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8))) {
            VCFHeader header = reader.getFileHeader();
            VCFHeaderVersion version = header.getVCFHeaderVersion();
            if (version != null && version != VCFHeaderVersion.VCF4_0 && version != VCFHeaderVersion.VCF4_1
                    && version != VCFHeaderVersion.VCF4_2) {
                throw new IllegalArgumentException("unsupported VCF transport version: " + version.getVersionString());
            }
            out.write("RuGATK-HTSJDK-variant-1\n##fileformat=VCFv4.2\n");
            for (VCFHeaderLine line : header.getMetaDataInInputOrder()) {
                if (line.getKey().equals("INFO") || line.getKey().equals("FORMAT") || line.getKey().equals("contig")) {
                    out.write("##" + line + "\n");
                }
            }
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
            if (header.hasGenotypingData()) out.write("\tFORMAT\t" + String.join("\t", header.getGenotypeSamples()));
            out.write('\n');
            for (VariantContext variant : reader) {
                out.write(record(variant, header));
                out.write('\n');
            }
        }
    }
}
