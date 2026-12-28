//! ReblockGVCF.onTraversalStart, before the block writer adds its GQ bands.
#![allow(non_snake_case)]
use super::{
    native_annotations::REMOVE, native_cli,
    native_engine::{createGenotypingEngine, ReblockEngine}, Options,
};
use crate::{
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    gatk_vcf_constants::*,
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    multi_variant_walker_native::MultiVariantWalker,
    variant_annotator_engine_native::InfoFieldAnnotation,
    variant_walker::native::user,
    variant_walker_base_native::{addCommandLine, enabled, internal},
};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFConstants, VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Kind,
    VCFInfoHeaderLine, VCFMetadataLine as Line, VCFStandardHeaderLines,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::lang::double;

const GVCF_BLOCK: &str = "GVCFBlock";

// GATKVCFHeaderLines entries needed even with all default annotations disabled.
fn rawDescriptions(lines: &mut Vec<Line>, legacy: bool) -> HtsResult<()> {
    let mut info = |key: &str, n: i32, kind: Kind, text: &str| -> HtsResult<()> {
        lines.push(VCFInfoHeaderLine::new(key, n, kind, text).map_err(internal)?.into());
        Ok(())
    };
    info(RAW_QUAL_APPROX_KEY, 1, Kind::Integer,
        "Sum of PL[0] values; used to approximate the QUAL score")?;
    info(AS_RAW_QUAL_APPROX_KEY, 1, Kind::String, "Allele-specific QUAL approximations")?;
    info(VARIANT_DEPTH_KEY, 1, Kind::Integer, "(informative) depth over variant genotypes")?;
    info(AS_VARIANT_DEPTH_KEY, 1, Kind::String,
        "Allele-specific (informative) depth over variant genotypes -- including ref, RAW format")?;
    info(RAW_GENOTYPE_COUNT_KEY, 3, Kind::Integer,
        "Counts of genotypes w.r.t. the reference allele in the following order: 0/0, 0/*, */*, i.e. all alts lumped together; for use in calculating excess heterozygosity")?;
    info(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, 2, Kind::Integer,
        "Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.")?;
    info(MAPPING_QUALITY_DEPTH_DEPRECATED, 1, Kind::Integer,
        "Depth over variant samples for better MQ calculation (deprecated -- use RAW_MQandDP instead.)")?;
    if legacy {
        info(RAW_RMS_MAPPING_QUALITY_DEPRECATED, 1, Kind::Float,
            "Raw data for RMS Mapping Quality (deprecated -- use RAW_MQandDP instead.)")?;
    }
    Ok(())
}

pub(super) fn onTraversalStart(
    args: &ParsedArguments<'_>,
    walker: &MultiVariantWalker,
    options: &Options,
    annotations: &[InfoFieldAnnotation],
    genotypes: GenotypeAnnotations,
) -> HtsResult<(VCFHeader, Vec<String>, ReblockEngine)> {
    // The merged VCFHeader contains metadata only. The sample union is
    // collected separately, including across shards of the same sample.
    let samples = walker.getSamplesForVariants();
    if samples.len() != 1 {
        return Err(user(format!(
            "Bad input: ReblockGVCF can take multiple input GVCFs, but they must be non-overlapping shards from the same sample.  Found samples [{}]",
            samples.join(", "),
        )));
    }
    let input = walker.getHeaderForVariants();
    if options.treeScoreThreshold > 0.0 && !input.hasInfoLine(TREE_SCORE) {
        return Err(user(format!(
            "-tree-score-threshold-to-no-call is set to value greater than 0: {}, but the {TREE_SCORE} annotation is not present in the input GVCF.",
            double::toString(options.treeScoreThreshold),
        )));
    }

    let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
    if warnEnabled() {
        for name in &options.formatAnnotationsToRemove {
            if input.getFormatHeaderLine(name).is_none() {
                crate::gatk_annotation_plugin_native::warning("ReblockGVCF", format_args!(
                    "FORMAT level annotation {name}, which was requested to be removed by --format-annotations-to-remove, not found in input GVCF header."
                ));
            }
        }
    }
    lines.retain(|line| !line.getKey().starts_with(GVCF_BLOCK) && match line {
        Line::Info(field) => field.getID() != RAW_RMS_MAPPING_QUALITY_DEPRECATED
            && !REMOVE.contains(&field.getID()),
        Line::Format(field) => !options.formatAnnotationsToRemove.iter().any(|id| id == field.getID()),
        _ => true,
    });
    if enabled(args, "add-output-vcf-command-line", true) {
        let command = native_cli::commandLine(args)?;
        addCommandLine(&mut lines, "ReblockGVCF", &command)?;
    }
    let engine = createGenotypingEngine(options)?;
    lines.extend(getVCFAnnotationDescriptionsWithGenotypes(annotations, false, genotypes)?);
    lines.push(VCFStandardHeaderLines::getInfoLine(VCFConstants::DEPTH_KEY)
        .map_err(internal)?.clone().into());
    rawDescriptions(&mut lines, input.hasInfoLine(RAW_RMS_MAPPING_QUALITY_DEPRECATED))?;
    for name in &options.annotationsToKeep {
        let field = input.getInfoHeaderLine(name).ok_or_else(|| user(format!(
            "{name} is not in header of input GVCF but was requested to be kept by annotations-to-keep argument."
        )))?;
        if field.getCountType() == Count::A {
            return Err(user(format!(
                "{name} is an allele specific annotation which is currently unsupported. Only fixed length annotations may be kept in reblocking."
            )));
        }
        lines.push(field.clone().into());
    }
    if options.addFiltersToFormatField {
        lines.push(VCFStandardHeaderLines::getFormatLine(VCFConstants::GENOTYPE_FILTER_KEY)
            .map_err(internal)?.clone().into());
    }
    // Enumerate the original FORMAT lines, even for fields removed above.
    let alleleBasedLengthAnnots = input.getFormatHeaderLines().into_iter()
        .filter(|f| matches!(f.getCountType(), Count::A | Count::R | Count::G))
        .map(|f| f.getID().to_owned())
        .collect();
    if native_cli::hasValue(args, "dbsnp") {
        lines.push(VCFStandardHeaderLines::getInfoLine(VCFConstants::DBSNP_KEY)
            .map_err(internal)?.clone().into());
    }
    // The RuHTSJDK constructor removes equal lines, retaining distinct
    // definitions that share a field name. Its VCF writer sorts the lines.
    let output = VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)?;
    Ok((output, alleleBasedLengthAnnots, engine))
}
