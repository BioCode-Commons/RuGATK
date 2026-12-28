//! Ordinary HaplotypeCaller output. One writer covers the traversal,
//! including hom-ref blocks that straddle assembly-region boundaries.
#![allow(non_snake_case)]

use super::{native_cli::Arguments, native_features::CallerOverlaps, CallerConfiguration};
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    feature_input::native::FeatureInput,
    gatk_annotation_plugin_native::{jointArgumentDefaults, warning},
    haplotype_caller_engine_native::{
        makeVCFWriter, writeHeader, HaplotypeCallerWriter, HeaderArguments,
    },
    queryname_sam::getCommandLineWithPlugins,
    read_threading_assembler_native::AssembledEventMapVariants,
    variant_walker::native::user,
    variant_walker_base_native::{addCommandLine, enabled},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::vcf::VCFMetadataLine,
};
use rupicard_barclay::argparser::{
    command_line_argument_parser::ParsedArguments, tagged_argument_parser::ParsedArgument,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};

#[path = "header.rs"]
mod metadata;

use metadata::{DEFAULT_GQ_BANDS, DEFAULT_GQ_LABELS};

// HC declares output itself. The remaining inherited GATKTool fields
// precede special arguments, read-filter options and annotation plugins.
const GATK_TOOL: &[(&str, Option<&str>)] = &[
    ("intervals", None),
    ("exclude-intervals", None),
    ("interval-set-rule", Some("UNION")),
    ("interval-padding", Some("0")),
    ("interval-exclusion-padding", Some("0")),
    ("interval-merging-rule", Some("ALL")),
    ("input", None),
    ("read-validation-stringency", Some("SILENT")),
    ("read-index", None),
    ("reference", None),
    ("sequence-dictionary", None),
    ("seconds-between-progress-updates", Some("10.0")),
    ("disable-sequence-dictionary-validation", Some("false")),
    ("create-output-bam-index", Some("true")),
    ("create-output-bam-md5", Some("false")),
    ("output-cram-version", Some("3.1")),
    ("create-output-variant-index", Some("true")),
    ("create-output-variant-md5", Some("false")),
    ("max-variants-per-shard", Some("0")),
    ("lenient", Some("false")),
    ("add-output-sam-program-record", Some("true")),
    ("add-output-vcf-command-line", Some("true")),
    ("cloud-prefetch-buffer", Some("40")),
    ("cloud-index-prefetch-buffer", Some("-1")),
    ("disable-bam-index-caching", Some("false")),
    ("sites-only-vcf-output", Some("false")),
    ("tmp-dir", None),
];

fn appendArgument(
    command: &mut String, cli: &Arguments<'_>, key: &str, value: &str, label: Option<&str>,
) -> HtsResult<()> {
    let tag = label.map(|text| ParsedArgument::of(key, text))
        .transpose().map_err(|e| Failure(1, e.to_string()))?;
    if value == "null" && tag.is_none() {
        command.push(' ');
        return Ok(());
    }
    command.push_str(" --");
    if let Some(t) = &tag {
        command.push_str(&t.getDisplayString(key));
    } else {
        command.push_str(key);
    }
    command.push(' ');
    match key {
        "ploidy-regions" | "dbsnp" | "comparison" | "alleles" | "population-callset" => {
            // FeatureInput.toString uses a tag prefix and a logical URI.
            // Keep the raw option spelling separate from the display value.
            let bound = match key {
                "population-callset" => cli.supportVariants.as_ref(),
                "alleles" => cli.alleles.as_ref(),
                _ => None,
            };
            let parsed;
            let input = if let Some(input) = bound {
                input
            } else {
                parsed = FeatureInput::fromParsedArgument(value, tag.as_ref())?;
                &parsed
            };
            command.push_str(input.toString()?.as_deref().unwrap_or("null"));
        }
        // The VCF destination is a GATKPath. bam-output is a String, so
        // its spelling (including any repeated separators) stays intact.
        "output" | "debug-assembly-region-state" | "pair-hmm-results-file" => {
            command.push_str(value);
            if let Some(t) = &tag {
                command.push_str(&t.getDisplayString(""));
            }
        }
        "contamination-fraction-per-sample-file" => {
            command.push_str(&rupicard_jdk::java::io::file::file_name(value));
        }
        // Barclay displays the boxed Double, Integer and Byte values.
        // The parser has already checked the range.
        "heterozygosity" | "indel-heterozygosity" | "heterozygosity-stdev"
        | "standard-min-confidence-threshold-for-calling" | "contamination-fraction-to-filter"
        | "flow-fill-empty-bins-value" | "activeregion-alt-multiplier"
        | "adaptive-pruning-initial-error-rate" | "pruning-lod-threshold"
        | "pruning-seeding-lod-threshold" | "error-correction-log-odds"
        | "expected-mismatch-rate-for-read-disqualification"
        | "dynamic-read-disqualification-threshold" | "active-probability-threshold" => {
            let x = double::parseDouble(&JStr::from(value)).map_err(|_| Failure(1, format!(
                "Argument {key} has a bad value: {value}. Failure constructing 'Double' from the string '{value}'."
            )))?;
            command.push_str(&double::toString(x));
        }
        "max-alternate-alleles" | "max-genotype-count" | "sample-ploidy"
        | "num-reference-samples-if-no-call" | "flow-likelihood-parallel-threads"
        | "flow-quantization-bins" | "flow-probability-scaling-factor" | "flow-order-cycle-length"
        | "gvcf-gq-bands" | "indel-size-to-eliminate-in-ref-model"
        | "max-effective-depth-adjustment-for-frd" | "mapping-quality-threshold-for-genotyping"
        | "kmer-size" | "num-pruning-samples" | "min-dangling-branch-length"
        | "max-num-haplotypes-in-population" | "min-pruning" | "max-unpruned-variants"
        | "num-matching-bases-in-dangling-end-to-recover" | "kmer-length-for-read-error-correction"
        | "min-observations-for-kmer-to-be-solid" | "base-quality-score-threshold"
        | "dragstr-het-hom-ratio" | "pair-hmm-gap-continuation-penalty"
        | "phred-scaled-global-read-mismapping-rate" | "min-base-quality-score" | "max-mnp-distance"
        | "reference-model-deletion-quality" | "allele-informative-reads-overlap-margin"
        | "smith-waterman-dangling-end-match-value" | "smith-waterman-dangling-end-mismatch-penalty"
        | "smith-waterman-dangling-end-gap-open-penalty"
        | "smith-waterman-dangling-end-gap-extend-penalty"
        | "smith-waterman-haplotype-to-reference-match-value"
        | "smith-waterman-haplotype-to-reference-mismatch-penalty"
        | "smith-waterman-haplotype-to-reference-gap-open-penalty"
        | "smith-waterman-haplotype-to-reference-gap-extend-penalty"
        | "smith-waterman-read-to-haplotype-match-value"
        | "smith-waterman-read-to-haplotype-mismatch-penalty"
        | "smith-waterman-read-to-haplotype-gap-open-penalty"
        | "smith-waterman-read-to-haplotype-gap-extend-penalty" | "flow-assembly-collapse-hmer-size"
        | "native-pair-hmm-threads" | "min-assembly-region-size" | "max-assembly-region-size"
        | "max-prob-propagation-distance" | "assembly-region-padding" | "padding-around-indels"
        | "padding-around-snps" | "padding-around-strs"
        | "max-extension-into-assembly-region-padding-legacy" | "max-reads-per-alignment-start" => {
            command.push_str(&integer(key, value)?.to_string());
        }
        _ => command.push_str(value),
    }
    Ok(())
}

fn getCommandLine(parsed: &ParsedArguments<'_>, cli: &Arguments<'_>) -> HtsResult<String> {
    let mut command = String::from("HaplotypeCaller");
    let mut defaults = Vec::with_capacity(
        metadata::DECLARATIONS.len() + DEFAULT_GQ_LABELS.len() + GATK_TOOL.len(),
    );
    for &(name, value) in metadata::DECLARATIONS {
        if parsed.has(name) {
            if matches!(name, "gvcf-gq-bands" | "kmer-size" | "comparison")
                && crate::queryname_sam::appendOriginalCollection(&mut command, parsed, name)
            {
                continue;
            }
            for (raw, label) in parsed.values(name).iter().zip(parsed.tags(name)) {
                appendArgument(&mut command, cli, name, raw, label.as_deref())?;
            }
        } else {
            match name {
                "gvcf-gq-bands" => defaults.extend(DEFAULT_GQ_LABELS.iter().map(|&v| (name, Some(v)))),
                "kmer-size" => defaults.extend([(name, Some("10")), (name, Some("25"))]),
                _ => defaults.push((name, (value != "null").then_some(value))),
            }
        }
    }
    defaults.extend_from_slice(GATK_TOOL);
    let [assembly, rms, prior, keep, decay, parentGq, depth] = jointArgumentDefaults(parsed);
    let plugins = [
        ("annotation", None), ("annotations-to-exclude", None), ("annotation-group", None),
        ("disable-tool-default-annotations", Some("false")), ("enable-all-annotations", Some("false")),
        ("founder-id", None), ("flow-order-for-annotations", None),
        assembly, rms, prior, keep, decay, parentGq, depth,
    ];
    Ok(getCommandLineWithPlugins(&command, parsed, &defaults, true, &plugins))
}

fn headerArguments(
    parsed: &ParsedArguments<'_>, cli: &Arguments<'_>, configuration: &CallerConfiguration<'_>,
) -> HtsResult<HeaderArguments> {
    let hasValue = |key: &str| parsed.get(key).is_some_and(|s| {
        s != "null" || parsed.tags(key).first().is_some_and(Option::is_some)
    });
    let collapse = "flow-assembly-collapse-hmer-size";
    Ok(HeaderArguments {
        annotateDiscovered: configuration.hcArgs.annotateDiscovered,
        // HC adds INFO AC, AF, AN, FORMAT PP and INFO PG only for a
        // bound population-callset. The assignment method's FORMAT fields
        // are handled independently in HaplotypeCallerEngine.makeVCFHeader.
        supportVariants: cli.supportVariants.is_some(),
        doNotRunPhysicalPhasing: configuration.args.doNotRunPhysicalPhasing,
        flowAssemblyCollapseHKerSize: parsed.get(collapse)
            .map(|v| integer(collapse, v)).transpose()?.unwrap_or(0),
        filterAlleles: enabled(parsed, "flow-filter-alleles", false),
        emitReferenceConfidence: configuration.args.emitReferenceConfidence(),
        dragstrParams: hasValue("dragstr-params-path"),
        genotypeAssignmentMethod: configuration.hcArgs.genotypeAssignmentMethod,
    })
}

fn header(
    parsed: &ParsedArguments<'_>,
    cli: &Arguments<'_>,
    configuration: &CallerConfiguration<'_>,
    overlaps: &CallerOverlaps,
) -> HtsResult<(HeaderArguments, Vec<VCFMetadataLine>)> {
    let args = headerArguments(parsed, cli, configuration)?;
    let mut descriptions = configuration.annotationPlan.descriptions(args.emitReferenceConfidence)?;
    overlaps.getOverlapNames(&mut descriptions)?;
    Ok((args, descriptions))
}

fn warnWriter(message: &str) {
    if warnEnabled() {
        warning("GATKVariantContextUtils", format_args!("{message}"));
    }
}

pub(super) fn openAssembledEventMapVariants(
    parsed: &ParsedArguments<'_>,
    cli: &Arguments<'_>,
    configuration: &CallerConfiguration<'_>,
    overlaps: &CallerOverlaps,
) -> HtsResult<Option<Box<AssembledEventMapVariants>>> {
    parsed.get("debug-assembly-variants-out").filter(|v| *v != "null").map(|raw| {
        AssembledEventMapVariants::open(
            raw, configuration.readsHeader.getSequenceDictionary(), &configuration.samples,
            || header(parsed, cli, configuration, overlaps), warnWriter,
        ).map(Box::new)
    }).transpose()
}

// The CLI has already entered the scoped BGZF configuration. Keep the
// underlying writer, header, traversal and final block flush in that scope.
pub(super) fn withWriter<T>(
    parsed: &ParsedArguments<'_>,
    cli: &Arguments<'_>,
    configuration: &CallerConfiguration<'_>,
    overlaps: &mut CallerOverlaps,
    body: impl FnOnce(&mut HaplotypeCallerWriter, &mut CallerOverlaps) -> HtsResult<T>,
) -> (HtsResult<T>, HtsResult<()>) {
    let mut vcfWriter = None;
    let result = (|| {
        let output = parsed.get("output")
            .filter(|v| *v != "null" || parsed.tags("output").first().is_some_and(Option::is_some))
            .ok_or_else(|| {
                Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
            })?;
        let output = HtsPath::new(output).map_err(user)?;
        let dictionary = configuration.readsHeader.getSequenceDictionary();
        // HaplotypeCaller.onTraversalStart calls HC's own makeVCFWriter.
        // GATKTool's interval wrapper, lenient option and shard limit are
        // not applied by that factory. -L already affected region traversal.
        let writer = vcfWriter.insert(makeVCFWriter(
            output.toPath().map_err(user)?,
            dictionary.clone(),
            enabled(parsed, "create-output-variant-index", true),
            enabled(parsed, "create-output-variant-md5", false),
            enabled(parsed, "sites-only-vcf-output", false),
            configuration.args.emitReferenceConfidence,
            cli.hcArgs.GVCFGQBands.as_deref().unwrap_or(DEFAULT_GQ_BANDS),
            configuration.args.floorBlocks,
            warnWriter,
        )?);
        let mut defaults = Vec::new();
        if enabled(parsed, "add-output-vcf-command-line", true) {
            addCommandLine(&mut defaults, "HaplotypeCaller", &getCommandLine(parsed, cli)?)?;
        }
        let (args, descriptions) = header(parsed, cli, configuration, overlaps)?;
        writeHeader(writer, dictionary, &configuration.samples, defaults, descriptions, &args)?;
        body(writer, overlaps)
    })();
    // HaplotypeCaller.closeTool runs even when VCF creation failed.
    // A failed VCF close interrupts engine shutdown. An earlier failure
    // during traversal still takes precedence over either close error.
    let closed = vcfWriter.as_mut().map_or(Ok(()), HaplotypeCallerWriter::close);
    (result, closed)
}
