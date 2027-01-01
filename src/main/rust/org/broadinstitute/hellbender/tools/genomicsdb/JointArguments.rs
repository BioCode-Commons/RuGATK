//! Shared native command line for the GATK 4.7.0.0 GenomicsDB tools.
//!
//! The descriptors mirror the argument collections and default plugin packages
//! of the pinned release. They include options recognized by GATK even where
//! the native backend cannot yet honor them. Reject those before any tool runs.
//! Paths and intervals retain their original spelling until the consumer binds
//! them. Suppressed list expansion is important for the GATK interval reader.
use crate::{
    default_gatk_variant_annotation_argument_collection as annotation_args,
    genotype_calculation_argument_collection as calculation_args,
    genotype_gvcfs_annotation_argument_collection::KEEP_SPECIFIC,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec, CommandLineArgumentParser, CommandLineException, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};
use std::ffi::OsStr;
use std::fmt;
use std::sync::OnceLock;

#[path = "../../cmdline/argumentcollections/DbsnpArgumentCollection.rs"]
pub(crate) mod dbsnp_argument_collection;
use crate::optional_read_input_argument_collection;

type Spec = ArgumentSpec<'static>;
const fn flag(name: &'static str, short: &'static str) -> Spec {
    Spec::new(name, short, true, false)
}
const fn list(name: &'static str, short: &'static str) -> Spec {
    Spec::new(name, short, false, true)
}
const fn value(name: &'static str, short: &'static str) -> Spec {
    Spec::new(name, short, false, false)
}

// GATKTool, CommandLineProgram, interval collections and read-filter plugins.
// Keep explicit help operands through file expansion so Main can apply
// jopt-simple's single-value check before tool-specific validation.
const COMMON: &[Spec] = &[
    Spec::new("help", "h", true, true),
    flag("genomicsdb-shared-posixfs-optimizations", ""),
    flag("genomicsdb-use-gcs-hdfs-connector", ""),
    list("intervals", "L").suppress_file_expansion(),
    list("exclude-intervals", "XL").suppress_file_expansion(),
    value("interval-set-rule", "isr"),
    value("interval-padding", "ip"),
    value("interval-exclusion-padding", "ixp"),
    value("interval-merging-rule", "imr"),
    optional_read_input_argument_collection::INPUT,
    value("read-validation-stringency", "VS"),
    list("read-index", "read-index").taggable(),
    value("reference", "R").taggable(),
    value("sequence-dictionary", "sequence-dictionary").taggable(),
    value(
        "seconds-between-progress-updates",
        "seconds-between-progress-updates",
    ),
    flag(
        "disable-sequence-dictionary-validation",
        "disable-sequence-dictionary-validation",
    ),
    flag("create-output-bam-index", "OBI"),
    flag("create-output-bam-md5", "OBM"),
    value("output-cram-version", ""),
    flag("create-output-variant-index", "OVI"),
    flag("create-output-variant-md5", "OVM"),
    value("max-variants-per-shard", ""),
    flag("lenient", "LE"),
    flag(
        "add-output-sam-program-record",
        "add-output-sam-program-record",
    ),
    flag("add-output-vcf-command-line", "add-output-vcf-command-line"),
    value("cloud-prefetch-buffer", "CPB"),
    value("cloud-index-prefetch-buffer", "CIPB"),
    flag("disable-bam-index-caching", "DBIC"),
    flag("sites-only-vcf-output", ""),
    value("tmp-dir", "").taggable(),
    value("verbosity", "verbosity"),
    flag("QUIET", ""),
    flag("use-jdk-deflater", "jdk-deflater"),
    flag("use-jdk-inflater", "jdk-inflater"),
    value("gcs-max-retries", "gcs-retries"),
    value("gcs-project-for-requester-pays", ""),
    value("gatk-config-file", ""),
];

// GATKTool registers these descriptors even for a header-only context.
pub(crate) const READ_FILTER_OPTIONS: &[Spec] = &[
    list("read-filter", "RF"),
    list("inverted-read-filter", "XRF"),
    list("disable-read-filter", "DF"),
    flag(
        "disable-tool-default-read-filters",
        "disable-tool-default-read-filters",
    ),
    value("ambig-filter-frac", ""),
    value("ambig-filter-bases", ""),
    list("read-filter-expression", ""),
    value("mate-too-distant-length", ""),
    list("library", "library"),
    flag("keep-reverse-strand-only", ""),
    value("minimum-mapping-quality", ""),
    value("maximum-mapping-quality", ""),
    value("filter-too-short", ""),
    flag("dont-require-soft-clips-both-ends", ""),
    value("max-clipped-bases", ""),
    list("keep-intervals", ""),
    list("black-listed-lanes", ""),
    value("keep-read-group", ""),
    list("read-group-black-list", ""),
    value("max-soft-clipped-ratio", ""),
    value("max-soft-clipped-leading-trailing-ratio", ""),
    value("max-fragment-length", ""),
    value("min-fragment-length", ""),
    list("read-name", ""),
    list("sample", "sample"),
    value("read-filter-tag", ""),
    value("read-filter-tag-comp", ""),
    value("read-filter-tag-op", ""),
    value("max-read-length", ""),
    value("min-read-length", ""),
    list("platform-filter-name", ""),
    value("read-filter-max-hmer", ""),
];

// GenomicsDBImport accepts repeated -V. GenotypeGVCFs accepts exactly one.
const IMPORT: &[Spec] = &[
    value("genomicsdb-workspace-path", ""),
    value("genomicsdb-update-workspace-path", ""),
    value("export-compatible-workspace", ""),
    value("genomicsdb-segment-size", ""),
    list("variant", "V"),
    value("genomicsdb-vcf-buffer-size", ""),
    flag("overwrite-existing-genomicsdb-workspace", ""),
    value("batch-size", ""),
    flag("consolidate", ""),
    value("sample-name-map", ""),
    flag("validate-sample-name-map", ""),
    flag("merge-input-intervals", ""),
    value("output-interval-list-to-file", ""),
    value("reader-threads", ""),
    value("max-num-intervals-to-import-in-parallel", ""),
    value(
        "merge-contigs-into-num-partitions",
        "merge-contigs-into-num-partitions",
    ),
    value("header", "").taggable(),
    flag("bypass-feature-reader", ""),
    flag("avoid-nio", ""),
];

const GENOTYPE_BEFORE_CALCULATION: &[Spec] = &[
    value("output", "O").taggable(),
    flag("include-non-variant-sites", "all-sites"),
    flag("merge-input-intervals", "merge-input-intervals"),
    flag("input-is-somatic", ""),
    value("tumor-lod-to-emit", "emit-lod"),
    value("somatic-quality-threshold", ""),
    value("allele-fraction-error", ""),
    flag("keep-combined-raw-annotations", "keep-combined"),
];
const GENOTYPE_AFTER_CALCULATION: &[Spec] = &[
    value("genomicsdb-max-alternate-alleles", ""),
    flag("call-genotypes", ""),
    flag("genomicsdb-use-bcf-codec", ""),
    flag("only-output-calls-starting-in-intervals", ""),
    list("force-output-intervals", "").suppress_file_expansion(),
    dbsnp_argument_collection::ARGUMENT,
    value("variant", "V"),
    value("variant-output-filtering", ""),
    KEEP_SPECIFIC,
    annotation_args::ANNOTATION,
    annotation_args::EXCLUDE,
    annotation_args::GROUP,
    annotation_args::DISABLE,
    annotation_args::ALL,
    list("founder-id", "founder-id"),
    value("pedigree", "ped").taggable(),
    list("flow-order-for-annotations", ""),
    flag("assembly-complexity-reference-mode", ""),
    flag("allow-old-rms-mapping-quality-annotation-data", ""),
    value("dirichlet-prior-pseudo-count", ""),
    flag("dirichlet-keep-prior-in-count", ""),
    value("pseudo-count-weight-decay-rate", ""),
    value("denovo-parent-gq-threshold", ""),
    value("denovo-depth-threshold", ""),
];

#[derive(Debug)]
pub enum ArgumentError {
    User(CommandLineException),
    Unsupported { tool: String, options: Vec<String> },
    UnknownTool(String),
    InvalidEncoding(usize),
}

impl fmt::Display for ArgumentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::User(e) => e.fmt(f),
            Self::Unsupported { tool, options } => {
                write!(f, "Native {tool} cannot yet honor {}", options.join(", "))
            }
            Self::UnknownTool(tool) => write!(f, "Unknown joint genotyping tool {tool}"),
            Self::InvalidEncoding(i) => write!(f, "Argument {i} is not valid UTF-8"),
        }
    }
}
impl std::error::Error for ArgumentError {}
impl From<CommandLineException> for ArgumentError {
    fn from(value: CommandLineException) -> Self {
        Self::User(value)
    }
}
impl ArgumentError {
    pub fn exit_code(&self) -> u8 {
        match self {
            Self::Unsupported { .. } => 69,
            _ => 1,
        }
    }
    fn invalid(message: String) -> Self {
        Self::User(CommandLineException {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException",
            message,
        })
    }
    fn missing(name: &str, reason: String) -> Self {
        Self::User(CommandLineException {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument",
            message: format!("Argument {name} was missing: {reason}"),
        })
    }
    fn bad(name: &str, raw: &str, reason: String) -> Self {
        Self::User(CommandLineException {
            class_name:
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
            message: format!("Argument {name} has a bad value: {raw}. {reason}"),
        })
    }
}

#[derive(Debug)]
pub struct ImportOptions {
    pub segment_size: i64,
    pub vcf_buffer_size: i64,
    pub consolidate: bool,
    pub shared_posix: bool,
    pub reader_threads: i32,
    pub batch_size: i32,
    pub max_intervals_in_parallel: i32,
    pub bypass_feature_reader: bool,
    pub merge_input_intervals: bool,
    pub validate_sample_name_map: bool,
    pub incremental: bool,
    pub get_intervals_from_existing_workspace: bool,
    pub overwrite_existing_workspace: bool,
    pub avoid_nio: bool,
}

#[derive(Debug)]
pub struct GenotypeOptions {
    pub max_alternate_alleles: i32,
    pub max_genotype_count: i32,
    pub max_genomicsdb_alternate_alleles: i32,
    pub sample_ploidy: i32,
    pub standard_confidence_for_calling: f64,
    pub use_bcf_codec: bool,
    pub include_non_variant_sites: bool,
    pub keep_combined_raw_annotations: bool,
    pub merge_input_intervals: bool,
}

#[derive(Debug)]
pub enum Action {
    Help,
    Version,
    Import(ImportOptions),
    Genotype(GenotypeOptions),
}

/// The raw GATKPath argument and its optional logical name and attributes.
/// Defer URI conversion and opening the file until GATKTool initializes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SourcePath<'a> {
    pub raw: &'a str,
    pub tag: Option<&'a str>,
}

#[derive(Debug)]
pub struct JointArguments {
    pub tool: &'static str,
    pub parsed: ParsedArguments<'static>,
    pub action: Action,
    pub add_output_vcf_command_line: bool,
    pub interval_padding: i32,
    pub interval_exclusion_padding: i32,
    pub quiet: bool,
    pub verbosity: &'static str,
}

impl JointArguments {
    /// Only explicitly supplied values are exposed here. Typed defaults are in action.
    pub fn has(&self, name: &str) -> bool {
        self.parsed.has(name)
    }
    pub fn get(&self, name: &str) -> Option<&str> {
        self.parsed.get(name).filter(|s| *s != "null")
    }
    pub fn values(&self, name: &str) -> &[String] {
        self.parsed.values(name)
    }
    pub fn tags(&self, name: &str) -> &[Option<String>] {
        self.parsed.tags(name)
    }
    pub fn occurrences(&self) -> impl Iterator<Item = (&'static str, Option<&str>)> + '_ {
        self.parsed.occurrences()
    }
    pub fn workspace(&self) -> Option<&str> {
        self.get("genomicsdb-update-workspace-path")
            .or_else(|| self.get("genomicsdb-workspace-path"))
    }
    fn single_path(&self, name: &str) -> Option<SourcePath<'_>> {
        let tag = self.tags(name).first().and_then(Option::as_deref);
        let raw = self.parsed.get(name)?;
        // A tagged value is resolved after the scalar null check in Barclay.
        if tag.is_none() && raw == "null" {
            return None;
        }
        Some(SourcePath { raw, tag })
    }
    pub fn reference(&self) -> Option<SourcePath<'_>> {
        self.single_path("reference")
    }
    pub fn master_sequence_dictionary(&self) -> Option<SourcePath<'_>> {
        self.single_path("sequence-dictionary")
    }
    /// OptionalReadInputArgumentCollection.getReadPathSpecifiers. The read
    /// inputs are independent of -V and retain declaration order and tags.
    pub fn read_paths(&self) -> impl ExactSizeIterator<Item = SourcePath<'_>> + '_ {
        optional_read_input_argument_collection::BorrowedReadInputs::new(&self.parsed)
            .getReadPathSpecifiers()
    }
    /// SequenceDictionaryValidationArgumentCollection.StandardValidationCollection.
    /// Disabling compatibility checks does not skip loading a specified dictionary
    /// or supplying a reference for CRAM input.
    pub fn perform_sequence_dictionary_validation(&self) -> bool {
        self.get("disable-sequence-dictionary-validation") != Some("true")
    }
    /// A more limited executor must check its own subset before opening files.
    /// Even an explicit false can affect the generated command line or a mutex.
    pub fn require_supported(&self, names: &[&str]) -> Result<(), ArgumentError> {
        check_supported(self.tool, &self.parsed, names, &[])
    }

    /// GenomicsDBImport and GenotypeGVCFs both transform the resolved
    /// intervals, after set operations, padding and exclusions.
    pub(crate) fn traversal_intervals(
        &self,
        dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
        span: bool,
    ) -> crate::failure::HtsResult<Vec<crate::simple_interval::SimpleInterval>> {
        let specs = self.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
        let resolved = crate::required_interval_argument_collection::resolveIntervals(
            &specs, &self.parsed, dictionary,
        )?;
        if !span {
            return Ok(resolved);
        }
        Self::spanning_intervals(&resolved)
    }

    pub(crate) fn spanning_intervals(
        resolved: &[crate::simple_interval::SimpleInterval],
    ) -> crate::failure::HtsResult<Vec<crate::simple_interval::SimpleInterval>> {
        use crate::{failure::Failure, simple_interval::Locatable};
        // Resolution returns dictionary order, so each contig has one run.
        let mut spanning = Vec::new();
        for run in resolved.chunk_by(|a, b| a.getContig() == b.getContig()) {
            let sites = run.iter().map(|r| Some(r as &dyn Locatable));
            if let Some(interval) = crate::interval_utils::getSpanningInterval(Some(sites))
                .map_err(|err| Failure(3, err.to_string()))?
            {
                spanning.push(interval);
            }
        }
        Ok(spanning)
    }
}

fn check_supported(
    tool: &str,
    args: &ParsedArguments<'_>,
    names: &[&str],
    extra: &[&str],
) -> Result<(), ArgumentError> {
    let options: Vec<_> = args
        .names()
        .filter(|n| {
            !matches!(*n, "arguments_file" | "help" | "version" | "showHidden")
                && !names.contains(n) && !extra.contains(n)
                && !READ_FILTER_OPTIONS.iter().any(|spec| spec.name == *n)
        })
        .map(|name| format!("--{name}"))
        .collect();
    if options.is_empty() {
        Ok(())
    } else {
        Err(ArgumentError::Unsupported {
            tool: tool.into(),
            options,
        })
    }
}

const IMPORT_OPTIONS: &[&str] = &[
    "tmp-dir",
    "consolidate",
    "genomicsdb-segment-size",
    "genomicsdb-vcf-buffer-size",
    "genomicsdb-shared-posixfs-optimizations",
    "genomicsdb-workspace-path",
    "genomicsdb-update-workspace-path",
    "export-compatible-workspace",
    "output-interval-list-to-file",
    "overwrite-existing-genomicsdb-workspace",
    "header",
    "reference",
    "input",
    "sequence-dictionary",
    "disable-sequence-dictionary-validation",
    "avoid-nio",
    "variant",
    "intervals",
    "sample-name-map",
    "reader-threads",
    "batch-size",
    "bypass-feature-reader",
    "validate-sample-name-map",
    "max-num-intervals-to-import-in-parallel",
    "merge-input-intervals",
    "add-output-vcf-command-line",
    "QUIET",
    "verbosity",
];
const GENOTYPE_OPTIONS: &[&str] = &[
    #[cfg(feature = "gkl-bgzf")]
    "max-variants-per-shard",
    "read-index",
    "read-validation-stringency",
    "disable-bam-index-caching",
    #[cfg(feature = "gkl-bgzf")]
    dbsnp_argument_collection::DBSNP_LONG_NAME,
    "tmp-dir",
    "use-jdk-deflater",
    "use-jdk-inflater",
    "create-output-variant-index",
    "create-output-variant-md5",
    "lenient",
    "sites-only-vcf-output",
    "annotate-with-num-discovered-alleles",
    // GenotypeGVCFsEngine creates a fresh minimal configuration set to
    // PREFER_PLS for both normal and force-output calls. The original
    // validated choice is still used in the displayed command line.
    "genotype-assignment-method",
    // GenotypeGVCFs.getGenomicsDBOptions forces called GTs independently
    // of the user's setting, which remains visible in the source header.
    "call-genotypes",
    // No external population panel or DRAGstr model is bound in this
    // path. GATK 4.7 always uses the new AF calculator.
    "num-reference-samples-if-no-call",
    #[cfg(feature = "gkl-bgzf")]
    "population-callset",
    "dont-use-dragstr-priors",
    "use-new-qual-calculator",
    "use-posteriors-to-calculate-qual",
    "allow-old-rms-mapping-quality-annotation-data",
    "heterozygosity",
    "heterozygosity-stdev",
    "indel-heterozygosity",
    "output",
    "reference",
    "input",
    "sequence-dictionary",
    "disable-sequence-dictionary-validation",
    "variant",
    "intervals",
    "merge-input-intervals",
    "force-output-intervals",
    "variant-output-filtering",
    "only-output-calls-starting-in-intervals",
    "annotation",
    "annotation-group",
    KEEP_SPECIFIC.name,
    "annotations-to-exclude",
    #[cfg(feature = "gkl-bgzf")]
    "flow-order-for-annotations",
    #[cfg(feature = "gkl-bgzf")]
    "assembly-complexity-reference-mode",
    #[cfg(feature = "gkl-bgzf")]
    "dirichlet-prior-pseudo-count",
    #[cfg(feature = "gkl-bgzf")]
    "dirichlet-keep-prior-in-count",
    #[cfg(feature = "gkl-bgzf")]
    "pseudo-count-weight-decay-rate",
    #[cfg(feature = "gkl-bgzf")]
    "enable-all-annotations",
    #[cfg(feature = "gkl-bgzf")]
    "founder-id",
    #[cfg(feature = "gkl-bgzf")]
    "denovo-parent-gq-threshold",
    #[cfg(feature = "gkl-bgzf")]
    "denovo-depth-threshold",
    "disable-tool-default-annotations",
    "include-non-variant-sites",
    "input-is-somatic",
    "tumor-lod-to-emit",
    "somatic-quality-threshold",
    "allele-fraction-error",
    "keep-combined-raw-annotations",
    "max-alternate-alleles",
    "max-genotype-count",
    "sample-ploidy",
    "genomicsdb-max-alternate-alleles",
    "standard-min-confidence-threshold-for-calling",
    "genomicsdb-use-bcf-codec",
    "add-output-vcf-command-line",
    "QUIET",
    "verbosity",
];

const INTERVAL_OPTIONS: &[&str] = &[
    "exclude-intervals",
    "interval-set-rule",
    "interval-padding",
    "interval-exclusion-padding",
    "interval-merging-rule",
];

fn integer(p: &ParsedArguments<'_>, name: &str, default: i32) -> Result<i32, ArgumentError> {
    let Some(raw) = p.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(CommandLineException {
            class_name:
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
            message: format!(
                "Illegal argument value: Argument '{name}' is not a nullable argument type."
            ),
        }
        .into());
    }
    parseInt(&JStr::from(raw)).map_err(|_| {
        ArgumentError::bad(
            name,
            raw,
            format!("Failure constructing 'Integer' from the string '{raw}'."),
        )
    })
}

fn at_least_one(p: &ParsedArguments<'_>, name: &str) -> Result<i32, ArgumentError> {
    let n = integer(p, name, 1)?;
    if n < 1 {
        return Err(CommandLineException {
            class_name:
                "org.broadinstitute.barclay.argparser.CommandLineException$OutOfRangeArgumentValue",
            message: format!("Argument {name} has a bad value: {n}. minimum allowed value 1"),
        }
        .into());
    }
    Ok(n)
}

// Long.parseLong consumes one UTF-16 code unit per digit. RuPicard JDK's
// public Integer parser shares its Character.digit table with Long.
fn long(p: &ParsedArguments<'_>, name: &str, default: i64) -> Result<i64, ArgumentError> {
    let Some(raw) = p.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(CommandLineException {
            class_name:
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
            message: format!(
                "Illegal argument value: Argument '{name}' is not a nullable argument type."
            ),
        }
        .into());
    }
    let bad = || {
        ArgumentError::bad(
            name,
            raw,
            format!("Failure constructing 'Long' from the string '{raw}'."),
        )
    };
    let digits = raw.strip_prefix(['+', '-']).unwrap_or(raw);
    if digits.is_empty() {
        return Err(bad());
    }
    let magnitude = digits
        .encode_utf16()
        .try_fold(0_i64, |value, c| {
            let digit = parseInt(&JStr::from_units(vec![c])).ok()?;
            value.checked_mul(10)?.checked_sub(i64::from(digit))
        })
        .ok_or_else(bad)?;
    if raw.starts_with('-') {
        Ok(magnitude)
    } else {
        magnitude.checked_neg().ok_or_else(bad)
    }
}

fn parse_import(p: &ParsedArguments<'_>) -> Result<ImportOptions, ArgumentError> {
    let segment_size = long(p, "genomicsdb-segment-size", 1048576)?;
    let vcf_buffer_size = long(p, "genomicsdb-vcf-buffer-size", 16384)?;
    if vcf_buffer_size < 1024 {
        return Err(CommandLineException {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException$OutOfRangeArgumentValue",
            message: format!("Argument genomicsdb-vcf-buffer-size has a bad value: {vcf_buffer_size}. minimum allowed value 1024.0"),
        }.into());
    }
    let reader_threads = at_least_one(p, "reader-threads")?;
    let batch_size = integer(p, "batch-size", 0)?;
    let max_intervals_in_parallel = at_least_one(p, "max-num-intervals-to-import-in-parallel")?;
    const WORKSPACE: &str = "genomicsdb-workspace-path";
    const UPDATE: &str = "genomicsdb-update-workspace-path";
    const MAP: &str = "sample-name-map";
    for (name, others, required) in [
        (WORKSPACE, [UPDATE, "output-interval-list-to-file"], true),
        (UPDATE, [WORKSPACE, "header"], true),
        ("variant", [MAP, "avoid-nio"], false),
    ] {
        let other: Vec<_> = others.iter().copied().filter(|n| p.has(n)).collect();
        if p.has(name) && !other.is_empty() {
            return Err(ArgumentError::invalid(format!(
                "Argument '{name}' cannot be used in conjunction with argument(s) {}",
                other.join(" ")
            )));
        }
        if required && !p.has(name) && other.is_empty() {
            return Err(ArgumentError::missing(
                name,
                format!(
                    "Argument '{name}' is required unless one of {{[{}]}} are provided",
                    others.join(", ")
                ),
            ));
        }
    }
    // GenomicsDBImport.onStartup checks these in order, before opening any inputs.
    let incremental = !matches!(p.get(UPDATE), None | Some("" | "null"));
    let compatible_export = p.has("export-compatible-workspace");
    if compatible_export {
        if !incremental || matches!(p.get("export-compatible-workspace"), None | Some("" | "null")) {
            return Err(ArgumentError::invalid(
                "Compatible export requires --genomicsdb-update-workspace-path SOURCE and --export-compatible-workspace DESTINATION".into(),
            ));
        }
        for name in p.names() {
            if !matches!(name, UPDATE | "export-compatible-workspace" | "arguments_file"
                | "help" | "version" | "showHidden" | "verbosity" | "QUIET" | "tmp-dir")
            {
                return Err(ArgumentError::invalid(format!(
                    "Cannot use --{name} with --export-compatible-workspace"
                )));
            }
        }
    }
    let get_intervals_from_existing_workspace = incremental
        && !matches!(
            p.get("output-interval-list-to-file"),
            None | Some("" | "null")
        );
    if p.values("variant").is_empty()
        && matches!(p.get(MAP), None | Some("null"))
        && !get_intervals_from_existing_workspace
        && !compatible_export
    {
        return Err(ArgumentError::missing(
            "variant",
            "One of --variant or --sample-name-map must be specified".into(),
        ));
    }
    let overwrite_existing_workspace =
        p.get("overwrite-existing-genomicsdb-workspace") == Some("true");
    if incremental && overwrite_existing_workspace {
        return Err(ArgumentError::invalid(
            "overwrite-existing-genomicsdb-workspace cannot be set to true when genomicsdb-update-workspace-path is set".into(),
        ));
    }
    let avoid_nio = p.get("avoid-nio") == Some("true");
    let bypass_feature_reader = p.get("bypass-feature-reader") == Some("true");
    if avoid_nio {
        let mut missing = Vec::new();
        if !bypass_feature_reader {
            missing.push("bypass-feature-reader");
        }
        if matches!(p.get("header"), None | Some("null")) {
            missing.push("header");
        }
        if !missing.is_empty() {
            return Err(ArgumentError::missing(
                &missing.join(" and "),
                "If --avoid-nio is set then --bypass-feature-reader and --header must also be specified.".into(),
            ));
        }
    }
    if matches!(
        p.get(UPDATE).or_else(|| p.get(WORKSPACE)),
        None | Some("" | "null")
    ) {
        // An empty path must never be interpreted as the current directory.
        return Err(ArgumentError::invalid(
            "No usable GenomicsDB workspace path was specified".into(),
        ));
    }
    Ok(ImportOptions {
        segment_size,
        vcf_buffer_size,
        consolidate: p.get("consolidate") == Some("true"),
        shared_posix: p.get("genomicsdb-shared-posixfs-optimizations") == Some("true"),
        reader_threads,
        batch_size,
        max_intervals_in_parallel,
        bypass_feature_reader,
        merge_input_intervals: p.get("merge-input-intervals") == Some("true"),
        validate_sample_name_map: p.get("validate-sample-name-map") == Some("true"),
        incremental,
        get_intervals_from_existing_workspace,
        overwrite_existing_workspace,
        avoid_nio,
    })
}

fn parse_genotype(p: &ParsedArguments<'_>) -> Result<GenotypeOptions, ArgumentError> {
    let defaults = calculation_args::GenotypeCalculationArgumentCollection::default();
    {
        use crate::genotype_assignment_method::GenotypeAssignmentMethod;
        integer(
            p,
            calculation_args::NUM_REF_SAMPLES_LONG_NAME,
            defaults.numRefIfMissing,
        )?;
        let name = calculation_args::GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME;
        if let Some(raw) = p.get(name).filter(|s| *s != "null") {
            if GenotypeAssignmentMethod::valueOf(raw).is_none() {
                let values = GenotypeAssignmentMethod::VALUES.map(|(_, value)| value);
                return Err(ArgumentError::bad(name, raw, format!(
                    "'{raw}' is not a valid value for GenotypeAssignmentMethod. Allowed values are Possible values: {{{}}} ",
                    values.join(", "),
                )));
            }
        }
    }
    if let Some(raw) = p.get("read-validation-stringency") {
        if !matches!(raw, "STRICT" | "LENIENT" | "SILENT" | "null") {
            return Err(ArgumentError::bad(
                "read-validation-stringency",
                raw,
                format!("'{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "),
            ));
        }
    }
    let name = calculation_args::CALL_CONFIDENCE_LONG_NAME;
    let standard_confidence_for_calling = match p.get(name) {
        None => defaults.standardConfidenceForCalling,
        Some(raw) => parseDouble(&JStr::from(raw)).map_err(|_| {
            ArgumentError::bad(
                name,
                raw,
                format!("Failure constructing 'Double' from the string '{raw}'."),
            )
        })?,
    };
    let options = GenotypeOptions {
        max_alternate_alleles: integer(
            p,
            calculation_args::MAX_ALTERNATE_ALLELES_LONG_NAME,
            defaults.maxAlternateAlleles,
        )?,
        max_genotype_count: integer(
            p,
            calculation_args::MAX_GENOTYPE_COUNT_LONG_NAME,
            defaults.maxGenotypeCount,
        )?,
        max_genomicsdb_alternate_alleles: integer(p, "genomicsdb-max-alternate-alleles", 50)?,
        sample_ploidy: integer(
            p,
            calculation_args::SAMPLE_PLOIDY_LONG_NAME,
            defaults.samplePloidy,
        )?,
        standard_confidence_for_calling,
        use_bcf_codec: p.get("genomicsdb-use-bcf-codec") == Some("true"),
        include_non_variant_sites: p.get("include-non-variant-sites") == Some("true"),
        keep_combined_raw_annotations: p.get("keep-combined-raw-annotations") == Some("true"),
        merge_input_intervals: p.get("merge-input-intervals") == Some("true"),
    };
    for name in ["output", "variant", "reference"] {
        if matches!(p.get(name), None | Some("null")) {
            return Err(ArgumentError::missing(
                name,
                format!("Argument '{name}' is required"),
            ));
        }
    }
    Ok(options)
}

/// The argument slice excludes the name of the tool. No lossy pathname conversion.
pub fn parse_os(tool: &str, args: &[impl AsRef<OsStr>]) -> Result<JointArguments, ArgumentError> {
    let args = args
        .iter()
        .enumerate()
        .map(|(i, arg)| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or(ArgumentError::InvalidEncoding(i + 1))
        })
        .collect::<Result<Vec<_>, _>>()?;
    parse(tool, &args)
}

pub fn parse(tool: &str, args: &[String]) -> Result<JointArguments, ArgumentError> {
    static IMPORT_FIELDS: OnceLock<Vec<Spec>> = OnceLock::new();
    static GENOTYPE_FIELDS: OnceLock<Vec<Spec>> = OnceLock::new();
    let (tool, fields, allowed) = match tool {
        "GenomicsDBImport" => (
            "GenomicsDBImport",
            IMPORT_FIELDS.get_or_init(|| [IMPORT, COMMON, READ_FILTER_OPTIONS].concat()),
            IMPORT_OPTIONS,
        ),
        "GenotypeGVCFs" => (
            "GenotypeGVCFs",
            GENOTYPE_FIELDS.get_or_init(|| {
                [
                    GENOTYPE_BEFORE_CALCULATION,
                    calculation_args::ARGUMENTS,
                    GENOTYPE_AFTER_CALCULATION,
                    COMMON,
                    READ_FILTER_OPTIONS,
                ]
                .concat()
            }),
            GENOTYPE_OPTIONS,
        ),
        other => return Err(ArgumentError::UnknownTool(other.into())),
    };
    let parsed = CommandLineArgumentParser::new(fields).parseArguments(args)?;
    let mut interval_padding = 0;
    let mut interval_exclusion_padding = 0;
    let action = if parsed.get("help") == Some("true") || parsed.values("help").len() > 1 {
        Action::Help
    } else if parsed.get("version") == Some("true") {
        Action::Version
    } else {
        // Convert the supplied integer before plugin validation. A valid value
        // still goes through the native option check below.
        let _ = crate::command_line_program_native::bindGcsMaxRetries(&parsed)?;
        let filters = crate::read_walker_native::library::has_header_arguments(&parsed);
        if filters {
            crate::read_walker_native::library::resolve_header_plugins(&parsed)
                .map_err(|error| ArgumentError::invalid(error.1))?;
        }
        check_supported(tool, &parsed, allowed, INTERVAL_OPTIONS)?;
        interval_padding = integer(&parsed, "interval-padding", 0)?;
        interval_exclusion_padding = integer(&parsed, "interval-exclusion-padding", 0)?;
        for (name, kind, values) in [
            ("interval-set-rule", "IntervalSetRule", ["UNION", "INTERSECTION"]),
            ("interval-merging-rule", "IntervalMergingRule", ["ALL", "OVERLAPPING_ONLY"]),
        ] {
            if let Some(raw) = parsed.get(name).filter(|raw| !values.contains(raw)) {
                return Err(ArgumentError::bad(name, raw, format!(
                    "'{raw}' is not a valid value for {kind}. Allowed values are Possible values: {{{}}} ",
                    values.join(", ")
                )));
            }
        }
        let action = if tool == "GenomicsDBImport" {
            Action::Import(parse_import(&parsed)?)
        } else {
            Action::Genotype(parse_genotype(&parsed)?)
        };
        if filters {
            crate::read_walker_native::library::check_header_arguments(&parsed)
                .map_err(|error| ArgumentError::invalid(error.1))?;
        }
        action
    };
    let verbosity = match parsed.get("verbosity") {
        _ if matches!(action, Action::Help | Action::Version) => "INFO",
        None | Some("INFO") => "INFO",
        Some("ERROR") => "ERROR",
        Some("WARNING") => "WARNING",
        Some("DEBUG") => "DEBUG",
        Some(raw) => return Err(ArgumentError::bad(
            "verbosity", raw,
            format!("'{raw}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} ")
        )),
    };
    Ok(JointArguments {
        tool,
        action,
        interval_padding,
        interval_exclusion_padding,
        verbosity,
        add_output_vcf_command_line: parsed.get("add-output-vcf-command-line") != Some("false"),
        quiet: parsed.get("QUIET") == Some("true"),
        parsed,
    })
}
