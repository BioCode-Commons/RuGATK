//! ArgumentDisplay order for GATK 4.7.0.0 GenotypeGVCFs.
use crate::{
    failure::HtsResult,
    genomicsdb_import_native_cli::command_line::tool_header_lines,
    joint_arguments::{GenotypeOptions, JointArguments},
};
use ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine;
use rupicard_jdk::java::lang::double;

const DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("output", None),
    ("include-non-variant-sites", Some("false")),
    ("merge-input-intervals", Some("false")),
    ("input-is-somatic", Some("false")),
    ("tumor-lod-to-emit", Some("3.5")),
    ("somatic-quality-threshold", Some("3.0")),
    ("allele-fraction-error", Some("0.001")),
    ("keep-combined-raw-annotations", Some("false")),
    ("use-posteriors-to-calculate-qual", Some("false")),
    ("dont-use-dragstr-priors", Some("false")),
    ("use-new-qual-calculator", Some("true")),
    ("annotate-with-num-discovered-alleles", Some("false")),
    ("heterozygosity", Some("0.001")),
    ("indel-heterozygosity", Some("1.25E-4")),
    ("heterozygosity-stdev", Some("0.01")),
    (
        "standard-min-confidence-threshold-for-calling",
        Some("30.0"),
    ),
    ("max-alternate-alleles", Some("6")),
    ("max-genotype-count", Some("1024")),
    ("sample-ploidy", Some("2")),
    ("population-callset", None),
    ("num-reference-samples-if-no-call", Some("0")),
    ("genotype-assignment-method", Some("USE_PLS_TO_ASSIGN")),
    ("genomicsdb-max-alternate-alleles", Some("50")),
    ("call-genotypes", Some("false")),
    ("genomicsdb-use-bcf-codec", Some("false")),
    ("genomicsdb-shared-posixfs-optimizations", Some("false")),
    ("genomicsdb-use-gcs-hdfs-connector", Some("false")),
    ("only-output-calls-starting-in-intervals", Some("false")),
    ("force-output-intervals", None),
    ("dbsnp", None),
    ("variant", None),
    ("variant-output-filtering", None),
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
    ("help", Some("false")),
    ("version", Some("false")),
    ("arguments_file", None),
    ("showHidden", Some("false")),
    ("verbosity", Some("INFO")),
    ("QUIET", Some("false")),
    ("use-jdk-deflater", Some("false")),
    ("use-jdk-inflater", Some("false")),
    ("gcs-max-retries", Some("20")),
    ("gcs-project-for-requester-pays", Some("")),
    ("disable-tool-default-read-filters", Some("false")),
    ("keep-specific-combined-raw-annotation", None),
    ("annotation", None),
    ("annotations-to-exclude", None),
    ("annotation-group", None),
    ("disable-tool-default-annotations", Some("false")),
    ("enable-all-annotations", Some("false")),
    ("founder-id", None),
    ("flow-order-for-annotations", None),
];

pub(super) fn get_default_tool_vcf_header_lines(
    args: &JointArguments,
    options: &GenotypeOptions,
) -> HtsResult<Vec<VCFMetadataLine>> {
    if !args.add_output_vcf_command_line {
        return Ok(vec![]);
    }
    let mut command = args.tool.to_owned();
    let mut defaults = String::new();
    let plugins = crate::gatk_annotation_plugin_native::jointArgumentDefaults(&args.parsed);
    for &(name, default) in DECLARATIONS.iter().chain(&plugins) {
        if !args.has(name) {
            if let Some(text) = default {
                defaults.push_str(" --");
                defaults.push_str(name);
                defaults.push(' ');
                defaults.push_str(text);
            }
            continue;
        }
        // Barclay joins explicit arguments with spaces. An explicitly
        // cleared scalar contributes an empty entry, keeping its separator.
        if matches!(name, "variant-output-filtering" | "dbsnp" | "population-callset"
            | "read-validation-stringency" | "genotype-assignment-method")
            && args.get(name).is_none()
            && args.tags(name).first().is_none_or(Option::is_none)
        {
            command.push(' ');
            continue;
        }
        // Barclay expands path lists for reading while retaining the
        // original filenames in the command displayed in the VCF header.
        if matches!(name, "input" | "read-index") && args.values(name).is_empty() {
            command.push(' ');
            continue;
        }
        if matches!(name, "input" | "read-index")
            && args.occurrences().any(|(key, raw)| {
                key == name && raw.is_some_and(|v| v.ends_with(".list") || v.ends_with(".args"))
            })
        {
            for (_, raw) in args.occurrences().filter(|(key, _)| *key == name) {
                command.push_str(" --");
                command.push_str(name);
                command.push(' ');
                command.push_str(raw.unwrap_or_default());
            }
            continue;
        }
        for (i, value) in args.values(name).iter().enumerate() {
            let tag = args.tags(name).get(i).and_then(|s| s.as_deref());
            if matches!(name, "dbsnp" | "population-callset") {
                use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
                use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
                let tag = tag.map(|s| ParsedArgument::of(name, s)).transpose()
                    .map_err(|e| crate::failure::Failure(1, e.to_string()))?;
                command.push_str(" --");
                if let Some(tag) = tag {
                    command.push_str(&tag.getDisplayString(name));
                    command.push(' ');
                    command.push_str(&tag.name);
                    command.push(':');
                } else {
                    command.push_str(name);
                    command.push(' ');
                }
                if let Some(workspace) = value.strip_prefix("gendb://") {
                    let absolute = std::path::absolute(workspace).map_err(super::error)?;
                    command.push_str("gendb://");
                    command.push_str(absolute.to_str().ok_or_else(|| super::error("Invalid workspace path"))?);
                } else {
                    let path = HtsPath::new(value).map_err(super::error)?;
                    command.push_str(path.getURIPath().unwrap_or(value));
                }
                continue;
            }
            command.push_str(" --");
            command.push_str(name);
            if let Some(t) = tag {
                command.push(':');
                command.push_str(t);
            }
            command.push(' ');
            match name {
                "interval-padding" => command.push_str(&args.interval_padding.to_string()),
                "interval-exclusion-padding" => {
                    command.push_str(&args.interval_exclusion_padding.to_string())
                }
                "max-alternate-alleles" => {
                    command.push_str(&options.max_alternate_alleles.to_string())
                }
                "max-genotype-count" => command.push_str(&options.max_genotype_count.to_string()),
                "genomicsdb-max-alternate-alleles" => {
                    command.push_str(&options.max_genomicsdb_alternate_alleles.to_string())
                }
                "sample-ploidy" => command.push_str(&options.sample_ploidy.to_string()),
                "num-reference-samples-if-no-call" | "denovo-parent-gq-threshold" | "denovo-depth-threshold"
                | "max-variants-per-shard" => {
                    use rupicard_jdk::java::lang::{integer, j_str::JStr};
                    let number = integer::parseInt(&JStr::from(value.as_str())).map_err(super::error)?;
                    command.push_str(&number.to_string());
                }
                "standard-min-confidence-threshold-for-calling" => {
                    command.push_str(&double::toString(options.standard_confidence_for_calling))
                }
                "heterozygosity" | "heterozygosity-stdev" | "indel-heterozygosity"
                | "dirichlet-prior-pseudo-count" | "pseudo-count-weight-decay-rate"
                | "tumor-lod-to-emit" | "somatic-quality-threshold" | "allele-fraction-error" => {
                    command.push_str(&double::toString(super::number(args, name, 0.0)?))
                }
                _ => command.push_str(value),
            }
            if let Some(t) = tag {
                command.push(':');
                command.push_str(t);
            }
        }
    }
    command.push_str(&defaults);
    tool_header_lines(args, command)
}
