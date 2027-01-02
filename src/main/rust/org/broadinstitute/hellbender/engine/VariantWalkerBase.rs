//! Local single-driver variant traversal, validation and VCF writer setup.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::{sequences, InputHeaders},
    queryname_sam::{exception, getCommandLineWithPlugins, run_with_usage},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::{checkIndex, resolveIntervals, ReadIntervalOptions},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_filter::VariantFilter,
    variant_filter_library::ALLOW_ALL_VARIANTS,
    variant_transformer::{identity, Identity, VariantTransformer},
    variant_walker::{native::user, DRIVING_VARIANT_FILE},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::RuntimeIOException, SAMSequenceDictionary, SAMSequenceRecord},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext,
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFMetadataLine,
            VCFReader, VCFSimpleHeaderLine, VCFStreamReader, VCFStreamRecord,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, fmt::Display, process::ExitCode};

// VariantWalkerBase.initializeFeatures also applies this lookahead to
// resource VCFs. Using the generic 1 kb window changes when errors surface.
pub(crate) const DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES: i32 = 100_000;
pub(crate) const OPTIONS: &[Spec<'static>] = &[
    Spec::new("variant", "V", false, false).required().taggable(),
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new("create-output-variant-md5", "OVM", true, false),
    Spec::new("sites-only-vcf-output", "", true, false),
    Spec::new("lenient", "", true, false),
    Spec::new("add-output-vcf-command-line", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

#[track_caller]
pub(crate) fn internal(error: impl Display) -> Failure {
    Failure(3, format!("{error}\nRust source: {}", std::panic::Location::caller()))
}

pub(crate) fn writerError(error: std::io::Error) -> Failure {
    use ruhtsjdk::htsjdk::variant::vcf::VCFEncoderError;
    if let Some(cause) = error.get_ref().and_then(|e| e.downcast_ref::<VCFEncoderError>()) {
        return exception(cause.className(), cause);
    }
    internal(error)
}

pub(crate) fn enabled(args: &ParsedArguments<'_>, name: &str, default: bool) -> bool {
    args.get(name).map_or(default, |v| v == "true")
}

// Barclay has validated the tag and attributes. FeatureInput.toString()
// shows only getTag(), while getCommandLine() needs the entire argument.
pub(crate) fn featureTagName(raw: &str) -> &str {
    raw.split_once(',').map_or(raw, |(name, _)| name)
}

// Barclay renders explicitly supplied values before all defaults. The
// FeatureInput display includes the tag's name in addition to the tagged key.
pub(crate) fn getCommandLine(
    args: &ParsedArguments<'_>,
    tool: &str,
    options: &[(&str, Option<&str>)],
) -> HtsResult<String> {
    let mut command = tool.to_owned();
    let mut defaults = Vec::new();
    // MultiVariantWalker declares variant before the VariantWalkerBase
    // output interval mode. Preserve the ordering of both explicit options.
    let outputMode = matches!(tool, "FilterAlignmentArtifacts" | "FilterMutectCalls")
        .then_some(("variant-output-filtering", None));
    for (name, default) in options.iter().copied().chain([("variant", None)]).chain(outputMode) {
        if !args.has(name) {
            defaults.push((name, default));
            continue;
        }
        // A list expansion changes the values used by the reader. Barclay
        // keeps the original operands for the complete collection in the header.
        if tool == "CombineGVCFs" && name == "variant" && args.originalCommandLineValues(name)
            .any(|s| s.ends_with(".list") || s.ends_with(".args"))
        {
            for value in args.originalCommandLineValues(name) {
                command.push_str(" --variant ");
                command.push_str(value);
            }
            continue;
        }
        let pairs = args.values(name).iter().zip(args.tags(name));
        // BaseFuncotatorArgumentCollection declares these two options as
        // HashSet<String>. List options, including annotation overrides,
        // retain their command-line order and may contain duplicates.
        let mut ordered = Vec::new();
        let mut supplied = Some(pairs);
        if matches!(tool, "FuncotateSegments" | "Funcotator")
            && matches!(name, "exclude-field" | "transcript-list")
        {
            let mut set = rupicard_jdk::java::util::hash_map::StringValueMap::default();
            for (value, tag) in supplied.take().unwrap() {
                set.put(Some(JStr::from(value.as_str())), (value, tag));
            }
            ordered.extend(set.values().copied());
        }
        for (value, tag) in supplied.into_iter().flatten().chain(ordered) {
            // Barclay keeps the separator for a cleared scalar FeatureInput.
            if tool == "FilterAlignmentArtifacts" && value == "null"
                && matches!(name, "variant-output-filtering" | "bam-output")
            {
                command.push(' ');
                continue;
            }
            if tool == "ScoreVariantAnnotations" && name == "snp-key" && value == "null" {
                command.push(' ');
                continue;
            }
            if name == "dbsnp" && value == "null" && tag.is_none() {
                command.push(' ');
                continue;
            }
            if tool == "GnarlyGenotyper" && value == "null"
                && matches!(name, "heterozygosity" | "genotype-assignment-method")
            {
                command.push(' ');
                continue;
            }
            let tag = tag.as_ref().map(|s| ParsedArgument::of(name, s)).transpose()
                .map_err(|e| Failure(1, e.to_string()))?;
            command.push_str(" --");
            if let Some(t) = &tag {
                command.push_str(&t.getDisplayString(name));
            } else {
                command.push_str(name);
            }
            command.push(' ');
            match name {
                "standard-min-confidence-threshold-for-calling" | "heterozygosity"
                | "indel-heterozygosity" | "heterozygosity-stdev" if tool == "GnarlyGenotyper" => {
                    let number = double::parseDouble(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&double::toString(number));
                }
                "sample-ploidy" if tool == "GnarlyGenotyper" => {
                    let number = rupicard_jdk::java::lang::integer::parseInt(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&number.to_string());
                }
                "drop-ratio" | "seed-split-factor" | "min-aligner-score-difference-per-base"
                | "min-mismatch-difference-per-base" if tool == "FilterAlignmentArtifacts" => {
                    let number = double::parseDouble(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&double::toString(number));
                }
                "max-reasonable-fragment-length" | "num-regular-contigs"
                | "minimum-seed-length" | "kmer-size" | "indel-start-tolerance"
                    if tool == "FilterAlignmentArtifacts" => {
                    let number = rupicard_jdk::java::lang::integer::parseInt(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&number.to_string());
                }
                "output" if matches!(tool, "FilterAlignmentArtifacts" | "CombineGVCFs") => {
                    command.push_str(value);
                    if let Some(t) = &tag {
                        command.push_str(&t.getDisplayString(""));
                    }
                }
                "variant" => {
                    command.push_str(value);
                    if let Some(t) = &tag {
                        command.push_str(&t.getDisplayString(""));
                    }
                }
                "aggregate" | "resource" | "germline-resource" | "mask" | "supporting-callsets" | "dbsnp"
                | "concordance" | "discordance" | "recal-file" => {
                    if let Some(t) = &tag {
                        command.push_str(&t.name);
                        command.push(':');
                    }
                    let path = HtsPath::new(value).map_err(user)?;
                    command.push_str(path.getURIPath().unwrap_or(value));
                }
                "f-score-beta" | "false-discovery-rate" | "initial-threshold" | "max-n-ratio"
                | "min-allele-fraction" | "contamination-estimate" | "log-snv-prior" | "log-indel-prior"
                | "log-artifact-prior" | "normal-p-value-threshold" | "pcr-slippage-rate"
                | "snp-calibration-sensitivity-threshold" | "indel-calibration-sensitivity-threshold"
                | "snp-tranche" | "indel-tranche" | "max-germline-probability" | "truth-sensitivity-filter-level" | "lod-score-cutoff"
                | "standard-deviation-threshold" | "shrinkage" | "dirichlet" | "prior-counts" | "bad-lod-score-cutoff"
                | "mq-jitter" | "target-titv" | "truth-sensitivity-tranche" | "vqslod-tranche"
                | "min-power" | "global-prior-snp" | "global-prior-indel" | "de-novo-prior"
                | "mendelian-violation-qual-threshold" | "max-fraction-filtered-genotypes"
                | "min-fraction-filtered-genotypes" | "max-nocall-fraction"
                | "select-random-fraction" | "remove-fraction-genotypes"
                | "min-sample-set-fraction-overlap" | "defragmentation-padding-fraction"
                | "clustering-interval-overlap" | "clustering-size-similarity" => {
                    let number = double::parseDouble(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&double::toString(number));
                }
                "max-events-in-region" | "max-events-in-haplotype" | "max-alt-allele-count"
                | "unique-alt-read-count" | "min-median-mapping-quality" | "min-median-base-quality"
                | "max-median-fragment-length-difference" | "min-median-read-position" | "min-reads-per-strand"
                | "min-slippage-length" | "distance-on-haplotype" | "long-indel-length"
                | "max-gaussians" | "max-negative-gaussians" | "max-iterations" | "k-means-iterations"
                | "maximum-training-variants" | "minimum-bad-variants" | "mq-cap-for-logit-jitter-transform"
                | "sample-every-Nth-variant" | "replicate" | "max-attempts"
                | "min-indel-spacing" | "cluster-size" | "cluster-window-size" | "mask-extension"
                | "min-sample-count" | "genomicsdb-max-alternate-alleles"
                | "max-indel-size" | "min-indel-size" | "max-filtered-genotypes"
                | "min-filtered-genotypes" | "max-nocall-number"
                | "min-base-quality-cutoff" | "max-validation-normal-count"
                | "autosomal-ref-copy-number" | "clustering-breakend-window" | "minimum-qs-score"
                | "maximum-number-of-unlabeled-variants" | "reservoir-sampling-random-seed"
                | "max-leading-bases" | "max-indel-length" | "num-reference-samples-if-no-call" | "break-bands-at-multiples-of"
                | "combine-variants-distance" | "max-distance" | "ref-padding"
                | "max-alternate-alleles" | "max-genotype-count" => {
                    let number = rupicard_jdk::java::lang::integer::parseInt(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&number.to_string());
                }
                _ => command.push_str(value),
            }
        }
    }
    // RequiredReadInputArgumentCollection declares input on the subclass.
    // Barclay visits it before ReadInputArgumentCollection's two fields.
    let validation = ("read-validation-stringency", Some("SILENT"));
    let input = ("input", None);
    let (first, second) = if tool == "FilterAlignmentArtifacts" {
        (input, validation)
    } else {
        (validation, input)
    };
    defaults.extend([
        ("intervals", None), ("exclude-intervals", None), ("interval-set-rule", Some("UNION")),
        ("interval-padding", Some("0")), ("interval-exclusion-padding", Some("0")),
        ("interval-merging-rule", Some("ALL")), first,
        second, ("read-index", None), ("reference", None), ("sequence-dictionary", None), ("seconds-between-progress-updates", Some("10.0")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("create-output-bam-index", Some("true")), ("create-output-bam-md5", Some("false")),
        ("output-cram-version", Some("3.1")), ("create-output-variant-index", Some("true")),
        ("create-output-variant-md5", Some("false")), ("max-variants-per-shard", Some("0")),
        ("lenient", Some("false")), ("add-output-sam-program-record", Some("true")),
        ("add-output-vcf-command-line", Some("true")), ("cloud-prefetch-buffer", Some("40")),
        ("cloud-index-prefetch-buffer", Some("-1")), ("disable-bam-index-caching", Some("false")),
        ("sites-only-vcf-output", Some("false")), ("tmp-dir", None),
    ]);
    // The SpecialArgumentsCollection precedes verbosity and QUIET in the default list.
    let fields;
    let plugins: &[(&str, Option<&str>)] = if tool == "CombineGVCFs" {
        let [assembly, rms, prior, keep, decay, parentGq, depth] =
            crate::gatk_annotation_plugin_native::jointArgumentDefaults(args);
        fields = [
            ("annotation", None),
            ("annotations-to-exclude", None),
            ("annotation-group", None),
            ("disable-tool-default-annotations", Some("false")),
            ("enable-all-annotations", Some("false")),
            ("founder-id", None),
            ("flow-order-for-annotations", None),
            assembly, rms, prior, keep, decay, parentGq, depth,
        ];
        &fields
    } else {
        &[]
    };
    let command = getCommandLineWithPlugins(&command, args, &defaults, true, plugins);
    Ok(command)
}

pub(crate) fn getDefaultToolVCFHeaderLines(
    lines: &mut Vec<VCFMetadataLine>,
    args: &ParsedArguments<'_>,
    tool: &str,
    options: &[(&str, Option<&str>)],
) -> HtsResult<()> {
    if enabled(args, "add-output-vcf-command-line", true) {
        let command = getCommandLine(args, tool, options)?;
        addCommandLine(lines, tool, &command)?;
    }
    Ok(())
}

pub(crate) fn addCommandLine(
    lines: &mut Vec<VCFMetadataLine>, tool: &str, command: &str,
) -> HtsResult<()> {
    let mut fields = VCFHeaderFields::new();
    fields.insert("ID", tool);
    fields.insert("CommandLine", command);
    fields.insert("Version", "4.7.0.0");
    fields.insert("Date", getDateTimeForDisplay()?);
    lines.push(VCFHeaderLine::new("source", tool).map_err(internal)?.into());
    lines.push(VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields).map_err(internal)?.into());
    Ok(())
}

pub(crate) struct VariantWalkerBase<R = Box<dyn VCFReader>> {
    reader: R,
    driving_path: Option<std::path::PathBuf>,
    dictionary: Option<SAMSequenceDictionary>,
    ranges: Vec<SimpleInterval>,
}

pub(crate) enum TableProjection<'a> {
    Columns(&'a [String]),
    InfoColumns(&'a [String], bool),
    Default,
    Wildcard,
}

enum IntervalAccess<'a> {
    Query,
    Traversal {
        table: Option<TableProjection<'a>>,
        intervals: ReadIntervalOptions,
        variant: Option<&'a HtsPath>,
        reference: Option<&'a ReferenceContext>,
        reads: Option<(&'a SAMSequenceDictionary, bool)>,
        temp: Option<&'a std::path::Path>,
    },
}

impl VariantWalkerBase {
    pub(crate) fn new(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
    ) -> HtsResult<Self> {
        Self::newWithReference(args, resources).map(|(walker, _)| walker)
    }

    pub(crate) fn newWithReference(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
    ) -> HtsResult<(Self, Option<ReferenceContext>)> {
        Self::newWithReaderError(args, resources, |_, e| user(e))
    }

    pub(crate) fn newWithReaderError(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        reader_error: fn(&std::path::Path, std::io::Error) -> Failure,
    ) -> HtsResult<(Self, Option<ReferenceContext>)> {
        Self::openWithDictionary(args, resources, Some(DRIVING_VARIANT_FILE), None,
            IntervalAccess::Query, reader_error, Self::defaultDictionary)
    }

    pub(crate) fn newForTraversal(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        intervals: ReadIntervalOptions,
        variant: Option<&HtsPath>,
        reference: Option<&ReferenceContext>,
        master: Option<&SAMSequenceDictionary>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<Self> {
        Self::prepareTraversal(args, resources, intervals, variant, reference, master, reads, temp, None)
    }

    // MultiVariantWalker constructs FeatureInput(path), even for a single -V.
    pub(crate) fn newMulti(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
    ) -> HtsResult<Self> {
        Self::openWithDictionary(args, resources, None, None,
            IntervalAccess::Query, |_, e| user(e), Self::defaultDictionary)
            .map(|(walker, _)| walker)
    }

    pub(crate) fn defaultDictionary(
        driving: Option<&SAMSequenceDictionary>,
        reference: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        // Prefer the driving VCF unless its contigs are known solely
        // from an index. In that case prefer a full reference dictionary.
        Ok(driving.filter(|d| d.getSequences().iter().any(|seq|
            seq.getSequenceLength() != SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH))
            .or(reference).or(driving).cloned())
    }

    pub(crate) fn newWithDictionary(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        master: Option<&SAMSequenceDictionary>,
        best: impl Fn(Option<&SAMSequenceDictionary>, Option<&SAMSequenceDictionary>)
            -> HtsResult<Option<SAMSequenceDictionary>>,
    ) -> HtsResult<Self> {
        Self::openWithDictionary(args, resources, Some(DRIVING_VARIANT_FILE), master,
            IntervalAccess::Query, |_, e| user(e), best)
            .map(|(walker, _)| walker)
    }

}

// Both reader types use the same header, dictionary, index, and interval
// checks. Select the local codec before opening the file, never by reopening it.
pub(crate) trait DrivingInput: From<Box<dyn VCFReader>> {
    fn local(path: &std::path::Path) -> std::io::Result<Self>;
    fn header(&self) -> &VCFHeader;
    fn indexed(&mut self) -> std::io::Result<bool>;
}

impl DrivingInput for Box<dyn VCFReader> {
    fn local(path: &std::path::Path) -> std::io::Result<Self> {
        Ok(Box::new(VCFFileReader::withRequirement(path, false)?))
    }
    fn header(&self) -> &VCFHeader { self.getHeader() }
    fn indexed(&mut self) -> std::io::Result<bool> { self.isQueryable() }
}

enum TextInput {
    Ordinary(Box<dyn VCFReader>),
    Encoded(VCFStreamReader),
}

impl From<Box<dyn VCFReader>> for TextInput {
    fn from(reader: Box<dyn VCFReader>) -> Self { Self::Ordinary(reader) }
}

impl DrivingInput for TextInput {
    fn local(path: &std::path::Path) -> std::io::Result<Self> {
        if VCFFileReader::isBCF(path) {
            return Box::<dyn VCFReader>::local(path).map(Self::Ordinary);
        }
        VCFStreamReader::openText(path, None, false).map(Self::Encoded)
    }

    fn header(&self) -> &VCFHeader {
        match self {
            Self::Ordinary(reader) => reader.getHeader(),
            Self::Encoded(reader) => reader.getHeader(),
        }
    }

    fn indexed(&mut self) -> std::io::Result<bool> {
        match self {
            Self::Ordinary(reader) => reader.isQueryable(),
            Self::Encoded(reader) => reader.isQueryable(),
        }
    }
}

impl<R: DrivingInput> VariantWalkerBase<R> {
    fn prepareTraversal(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        intervals: ReadIntervalOptions,
        variant: Option<&HtsPath>,
        reference: Option<&ReferenceContext>,
        master: Option<&SAMSequenceDictionary>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        temp: Option<&std::path::Path>,
        table: Option<TableProjection<'_>>,
    ) -> HtsResult<Self> {
        // VariantWalkerBase prefers a full driving dictionary. An absent
        // or index-only dictionary falls back to GATKTool's master first.
        Self::openWithDictionary(args, resources, Some(DRIVING_VARIANT_FILE), master,
            IntervalAccess::Traversal { table, intervals, variant, reference, reads, temp },
            crate::feature_interval_iterator_native::drivingHeaderError, |driving, reference| {
                VariantWalkerBase::defaultDictionary(driving, master.or(reference).or_else(|| reads.map(|r| r.0)))
            })
            .map(|(walker, _)| walker)
    }

    fn openWithDictionary(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        drivingName: Option<&str>,
        master: Option<&SAMSequenceDictionary>,
        intervalAccess: IntervalAccess<'_>,
        reader_error: fn(&std::path::Path, std::io::Error) -> Failure,
        best: impl Fn(Option<&SAMSequenceDictionary>, Option<&SAMSequenceDictionary>)
            -> HtsResult<Option<SAMSequenceDictionary>>,
    ) -> HtsResult<(Self, Option<ReferenceContext>)> {
        let query = matches!(intervalAccess, IntervalAccess::Query);
        // A traversal already opened its reference before initializing reads.
        // Query clients still receive their own reference context on success.
        let context = if query {
            let path = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
            path.as_ref().map(IOPath::toPath).transpose().map_err(user)?
                .map(ReferenceContext::new).transpose()?
        } else {
            None
        };
        for key in ["aggregate", "resource", "germline-resource", "dbsnp", "supporting-callsets", "recal-file"] {
            for (name, tag) in args.values(key).iter().zip(args.tags(key)) {
                let resource = FeatureDataSource::new(name, tag.as_deref().map(featureTagName)).map_err(|failure| {
                    // A recalibration track may not have a VCF suffix. On a failed
                    // open, distinguish an unrecognized resource from a bad VCF.
                    if key == "recal-file" && failure.0 == 2 {
                        use ruhtsjdk::htsjdk::variant::vcf::{VCFCodec, VCF3Codec};
                        if let Ok(input) = HtsPath::new(name) {
                            if let Ok(path) = input.toPath() {
                                if path.is_file() && !VCFFileReader::isBCF(path)
                                    && !VCFCodec::new().canDecode(input.getURIString())
                                    && !VCF3Codec::new().canDecode(input.getURIString())
                                {
                                    return user(format!("Cannot read {} because no suitable codecs found", input.getURIString()));
                                }
                            }
                        }
                    }
                    failure
                })?;
                resources.push(resource);
            }
        }
        // initializeDrivingVariants copies the bound path after reference
        // startup. An explicitly cleared scalar reaches this point as null.
        let query_input;
        let input = match &intervalAccess {
            IntervalAccess::Query => {
                query_input = args.get("variant").map(HtsPath::new).transpose().map_err(user)?;
                query_input.as_ref()
            }
            IntervalAccess::Traversal { variant, .. } => *variant,
        }.ok_or_else(|| exception("java.lang.IllegalArgumentException", "object cannot be null."))?;
        let name = input.getRawInputString();
        // VariantWalker.initializeDrivingVariants constructs FeatureInput(path, name).
        // Only the copy is renamed. The original tag and attributes still belong
        // to the argument rendered in the VCF command line.
        let tag = args.tags("variant").first().and_then(Option::as_deref).map(featureTagName);
        if let (Some(old), Some(new)) = (tag, drivingName) {
            if crate::command_line_program_native::warnEnabled() {
                crate::gatk_annotation_plugin_native::warning("FeatureInput", format_args!(
                    "FeatureInput: user-provided tag name {old} will be replaced with {new}"
                ));
            }
        }
        let workspace = name.strip_prefix("gendb://");
        let path = if workspace.is_some() { None } else { Some(input.toPath().map_err(user)?) };
        let mut reader = if let Some(workspace) = workspace {
            let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?
                .ok_or_else(|| user("You must provide a reference if you want to load from GenomicsDB"))?;
            let reference = reference.toPath().map_err(user)?.to_str()
                .ok_or_else(|| user("Non-UTF-8 reference path"))?;
            let mut db = crate::genomicsdb_options::GenomicsDBArgumentCollection::default();
            db.useBCFCodec = enabled(args, "genomicsdb-use-bcf-codec", false);
            db.callGenotypes = enabled(args, "call-genotypes", false);
            if let Some(raw) = args.get("genomicsdb-max-alternate-alleles") {
                db.maxDiploidAltAllelesThatCanBeGenotyped =
                    crate::apply_bqsr_unique_arguments::integer("genomicsdb-max-alternate-alleles", raw)?;
            }
            let options = crate::genomicsdb_options::GenomicsDBOptions::withArguments(
                Some(reference), db,
            )?;
            crate::feature_data_source_native::getGenomicsDBVariantReader(
                std::path::Path::new(workspace), options,
            )?.into()
        } else {
            let path = path.expect("local variant path");
            match &intervalAccess {
                IntervalAccess::Traversal { temp, .. } =>
                    crate::feature_manager_native::checkFeatureInput(*temp, path, input.getURI())?,
                IntervalAccess::Query if !path.try_exists().map_err(user)? =>
                    return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", input.getURI()))),
                IntervalAccess::Query => {}
            }
            crate::feature_manager_native::checkDrivingVariantCodec(path, input.getURIString())?;
            if let IntervalAccess::Traversal { table: Some(projection), .. } = &intervalAccess {
                let table = match projection {
                    TableProjection::Columns(keys) => VCFFileReader::withTableColumns(path, false, keys),
                    TableProjection::InfoColumns(keys, site_only) =>
                        VCFFileReader::withCachedTableColumns(path, false, keys, *site_only),
                    TableProjection::Default => VCFFileReader::withDefaultTable(path, false),
                    TableProjection::Wildcard => VCFFileReader::withWildcardTable(path, false),
                };
                let reader: Box<dyn VCFReader> = Box::new(table.map_err(|e| reader_error(path, e))?);
                reader.into()
            } else {
                R::local(path).map_err(|e| reader_error(path, e))?
            }
        };
        let indexed = reader.indexed().map_err(user)?;
        checkIndex(name, drivingName.or(tag), indexed)?;
        let mut variantDictionary =
            crate::variant_walker::native::drivingSequenceDictionary(reader.header())?;
        if let Some(path) = path.filter(|_| indexed && variantDictionary.as_ref().is_none_or(|d| d.getSequences().is_empty())) {
            variantDictionary = crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
                path, input.getURIString(),
            )?;
        }
        let (reference, reads) = match &intervalAccess {
            IntervalAccess::Query => (context.as_ref(), None),
            IntervalAccess::Traversal { reference, reads, .. } => (*reference, *reads),
        };
        let reference = reference.map(ReferenceContext::getSequenceDictionary).transpose()?;
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let hasIntervals = if query {
            args.has("intervals") || args.has("exclude-intervals")
        } else {
            !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty()
        };
        // Interval resolution calls the override before dictionary validation.
        // With no intervals, a master/feature mismatch takes precedence.
        let select = || best(variantDictionary.as_ref(), reference);
        let mut selected = None;
        let ranges = if hasIntervals {
            selected = Some(select()?);
            let dictionary = selected.as_ref().and_then(Option::as_ref)
                .ok_or_else(|| user("No sequence dictionary available"))?;
            let ranges = match intervalAccess {
                IntervalAccess::Query => {
                    let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
                    resolveIntervals(&specs, args, dictionary)?
                }
                IntervalAccess::Traversal { intervals, .. } => intervals.resolve(args, dictionary)?.0,
            };
            if !indexed && query {
                return Err(user(format!("Input {name} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
            }
            ranges
        } else { Vec::new() };
        let mut features = Vec::new();
        if validate {
            for resource in resources {
                if let Some(d) = resource.reader.getHeader().getSequenceDictionary().map_err(user)? {
                    features.push(sequences(&d)?);
                }
            }
            if let Some(d) = &variantDictionary { features.push(sequences(d)?); }
            if !query {
                let mut inputs = InputHeaders::forVariantWalker(master, reference)?;
                if let Some((dictionary, cram)) = reads {
                    inputs.reads = Some(sequences(dictionary)?);
                    inputs.has_cram = cram;
                }
                // The driving dictionary was appended last. Reuse that
                // view for validation, including the index-only fallback.
                let views = features.iter().map(Vec::as_slice).collect::<Vec<_>>();
                let driving = variantDictionary.as_ref().and_then(|_| views.last().copied());
                inputs.validate_sequence_dictionaries(driving, &views)?;
            } else if let Some(m) = master {
                let names = sequences(m)?;
                if let Some(r) = reference {
                    validateDictionaries("master sequence dictionary", &names, "reference", &sequences(r)?, false)?;
                }
                for feature in &features {
                    validateDictionaries("master sequence dictionary", &names, "features", feature, false)?;
                }
            }
        }
        let dictionary = match selected { Some(d) => d, None => select()? };
        if validate && query {
            let refDict = reference.map(sequences).transpose()?;
            let bestDict = dictionary.as_ref().map(sequences).transpose()?;
            for feature in &features {
                if let Some(r) = &refDict {
                    validateDictionaries("reference", r, "features", feature, false)?;
                }
                if let Some(b) = &bestDict {
                    validateDictionaries("best available", b, "features", feature, false)?;
                }
            }
        }
        // VariantWalker.onStartup calls FeatureDataSource.setIntervalsForTraversal
        // after dictionary validation. Empty traversal intervals clear the limit.
        if !indexed && !query && !ranges.is_empty() {
            return Err(user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
        }
        let driving_path = if query { None } else { path.map(std::path::Path::to_owned) };
        Ok((Self { reader, dictionary, ranges, driving_path }, context))
    }

}

impl VariantWalkerBase {
    pub(crate) fn getBestAvailableSequenceDictionary(&self) -> Option<&SAMSequenceDictionary> {
        self.dictionary.as_ref()
    }

    pub(crate) fn getIntervals(&self) -> &[SimpleInterval] {
        &self.ranges
    }

    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        self.reader.getHeader()
    }

    pub(crate) fn createVCFWriter(
        &mut self,
        args: &ParsedArguments<'_>,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        self.createVCFWriterAt(args, args.get("output").unwrap())
    }

    pub(crate) fn createVCFWriterAt(
        &mut self,
        args: &ParsedArguments<'_>,
        output: &str,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        Self::createVCFWriterWithDictionary(args, &mut self.dictionary, output)
    }

    pub(crate) fn createVCFWriterWithDictionary(
        args: &ParsedArguments<'_>,
        dictionary: &mut Option<SAMSequenceDictionary>,
        output: &str,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        Self::writerWithOptions(args, dictionary, output, false, false, None)
    }

    pub(crate) fn createVCFWriterWithShardLimit(
        args: &ParsedArguments<'_>,
        dictionary: &mut Option<SAMSequenceDictionary>,
        output: &str,
        maxVariantsPerShard: i32,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        Self::writerWithOptions(args, dictionary, output, false, false, Some(maxVariantsPerShard))
    }

    pub(crate) fn createVCFWriterWithClosePolicy(
        &mut self,
        args: &ParsedArguments<'_>,
        output: &str,
        discardUnflushedOnDrop: bool,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        self.createWriter(args, output, discardUnflushedOnDrop, false)
    }

    pub(crate) fn createWriter(
        &mut self,
        args: &ParsedArguments<'_>,
        output: &str,
        discardUnflushedOnDrop: bool,
        includeCause: bool,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        Self::writerWithOptions(args, &mut self.dictionary, output, discardUnflushedOnDrop, includeCause, None)
    }

    pub(crate) fn writerWithOptions(
        args: &ParsedArguments<'_>,
        dictionary: &mut Option<SAMSequenceDictionary>,
        output: &str,
        discardUnflushedOnDrop: bool,
        includeCause: bool,
        shardLimit: Option<i32>,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        let output = HtsPath::new(output).map_err(user)?;
        let path = output.toPath().map_err(user)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder.setDiscardUnflushedOnDrop(discardUnflushedOnDrop);
        builder.clearOptions();
        if shardLimit.unwrap_or(0) == 0 {
            builder.setOutputPath(path).map_err(internal)?;
            if VariantContextWriterBuilder::determineOutputTypeFromFile(path).map_err(internal)?
                == OutputType::UNSPECIFIED
            {
                builder.setOutputFileType(OutputType::VCF).map_err(internal)?;
            }
        }
        if enabled(args, "create-output-variant-index", true) {
            if dictionary.is_some() {
                builder.setReferenceDictionary(dictionary.take()).setOption(Options::INDEX_ON_THE_FLY);
            } else if crate::command_line_program_native::warnEnabled() {
                crate::gatk_annotation_plugin_native::warning("GATKTool", format_args!(
                    "A variant index will not be created - a sequence dictionary is required to create an output index"
                ));
            }
        }
        if enabled(args, "sites-only-vcf-output", false) { builder.setOption(Options::DO_NOT_WRITE_GENOTYPES); }
        if enabled(args, "lenient", false) { builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER); }
        builder.setCreateMD5(enabled(args, "create-output-variant-md5", false));
        if let Some(limit) = shardLimit {
            return crate::sharding_vcf_writer_native::build(builder, path, limit).map_err(internal);
        }
        builder.build().map_err(|e| {
            if let Some(runtime) = e.get_ref().and_then(|x| x.downcast_ref::<RuntimeIOException>()) {
                if includeCause && runtime.getCause().and_then(|x| x.downcast_ref::<std::io::Error>())
                    .is_some_and(|x| x.kind() == std::io::ErrorKind::NotFound)
                {
                    return exception("htsjdk.samtools.util.RuntimeIOException",
                        format!("{e}\nCaused by: java.nio.file.NoSuchFileException: {}", path.display()));
                }
                exception("htsjdk.samtools.util.RuntimeIOException", e)
            } else { internal(e) }
        })
    }

    pub(crate) fn makePreVariantFilterTransformer(&self) -> Identity {
        identity()
    }

    pub(crate) fn makePostVariantFilterTransformer(&self) -> Identity {
        identity()
    }

    pub(crate) fn traverse(
        &mut self,
        apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.getTransformedVariantStream(
            self.makePreVariantFilterTransformer(),
            &ALLOW_ALL_VARIANTS,
            self.makePostVariantFilterTransformer(),
            apply,
        )
    }

    // Resolve the chain once per traversal. Generic dispatch keeps the
    // default identity and allow-all path free of per-record allocation.
    pub(crate) fn getTransformedVariantStream(
        &mut self,
        mut preTransformer: impl VariantTransformer,
        filter: &impl VariantFilter,
        mut postTransformer: impl VariantTransformer,
        mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let ranges = &self.ranges;
        for i in 0..ranges.len().max(1) {
            let mut cursor = match ranges.get(i) {
                Some(region) => self.reader.query(region.getContig(), region.getStart(), region.getEnd()),
                None => self.reader.iterator(),
            }.map_err(|e| crate::feature_interval_iterator_native::drivingRecordError(self.driving_path.as_deref(), e))?;
            for row in cursor.by_ref() {
                let mut vc = row.map_err(|e| crate::feature_interval_iterator_native::drivingRecordError(self.driving_path.as_deref(), e))?;
                if i > 0 {
                    let prev = &ranges[i-1];
                    if prev.getContig() == vc.getContig() && prev.getStart() <= vc.getEnd()
                        && prev.getEnd() >= vc.getStart() { continue; }
                }
                preTransformer.apply(&mut vc)?;
                if filter.test(&vc) {
                    postTransformer.apply(&mut vc)?;
                    // The original walker constructs a one-based SimpleInterval
                    // for each transformed record delivered to the tool.
                    SimpleInterval::validatePositions(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                        .map_err(|e| Failure(3, e.to_string()))?;
                    apply(vc)?;
                }
            }
            cursor.close();
        }
        Ok(())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        self.reader.close().map_err(user)
    }
}

pub(crate) fn run_cli(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    run_cli_with_plugins(args, specific, |_| Ok(()), |parsed, ()| execute(parsed))
}

pub(crate) fn run_cli_with_usage(
    name: &str,
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    let usage = crate::main_program::ToolUsage::from_pages(name);
    crate::variant_walker::native::report(run_with_tool_usage(
        args,
        specific,
        usage,
        |parsed| {
            crate::read_input_argument_collection::bindReadValidationStringency(parsed)
                .inspect_err(|_| {
                    if let Some(tool) = usage {
                        tool.print_parse_error_usage();
                    }
                })?;
            Ok(())
        },
        |parsed, ()| execute(parsed),
    ))
}

pub(crate) fn run_cli_with_plugins<T>(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> ExitCode {
    crate::variant_walker::native::report(run_with_plugins(args, specific, setup, execute))
}

pub(crate) fn run_with_plugins<T>(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> HtsResult<()> {
    run_with_tool_usage(args, specific, None, setup, execute)
}

pub(crate) fn run_with_tool_usage<T>(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    usage: Option<crate::main_program::ToolUsage>,
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut options = specific.to_vec();
    // Reference-dependent walkers may supply a required reference argument.
    options.extend(OPTIONS.iter().filter(|opt| !specific.iter().any(|s| s.name==opt.name)).copied());
    #[cfg(feature = "gkl-bgzf")]
    if matches!(usage, Some(crate::main_program::ToolUsage::CombineGVCFs | crate::main_program::ToolUsage::ReblockGVCF)) {
        options.extend_from_slice(crate::joint_arguments::READ_FILTER_OPTIONS);
    }
    run_with_usage(args, &options, crate::gkl_bgzf::Level::Launcher, usage, setup, |parsed, _, state| {
        let level = if let Some(tool @ crate::main_program::ToolUsage::Embedded(..)) = usage {
            crate::logging_utils::bindVerbosity(parsed.get("verbosity"))
                .inspect_err(|_| tool.print_parse_error_usage())?
        } else {
            Some(crate::logging_utils::parseVerbosity(parsed.get("verbosity").unwrap_or("INFO"))?)
        };
        crate::logging_utils::withBoundVerbosity(level, || {
            for warning in &parsed.warnings {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
            execute(parsed, state)
        })
    })
}


impl VariantWalkerBase {
    pub(crate) fn drivingReader(&mut self) -> &mut dyn VCFReader {
        self.reader.as_mut()
    }
    pub(crate) fn installMergedDictionary(&mut self, dictionary: SAMSequenceDictionary) {
        self.dictionary = Some(dictionary);
    }
}

/// Table projection is opt-in and never changes the regular walker API.
pub(crate) enum TextTraversal {
    Ordinary(VariantWalkerBase),
    Encoded {
        reader: VCFStreamReader,
        ranges: Vec<SimpleInterval>,
        driving_path: Option<std::path::PathBuf>,
    },
}

impl TextTraversal {
    pub(crate) fn newForTraversal(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        intervals: ReadIntervalOptions,
        variant: Option<&HtsPath>,
        reference: Option<&ReferenceContext>,
        master: Option<&SAMSequenceDictionary>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        temp: Option<&std::path::Path>,
        encoded: bool,
        table: Option<TableProjection<'_>>,
    ) -> HtsResult<Self> {
        if !encoded {
            return VariantWalkerBase::prepareTraversal(
                args, resources, intervals, variant, reference, master, reads, temp, table,
            ).map(Self::Ordinary);
        }
        let VariantWalkerBase { reader, dictionary, ranges, driving_path } =
            VariantWalkerBase::<TextInput>::prepareTraversal(
                args, resources, intervals, variant, reference, master, reads, temp, None,
            )?;
        Ok(match reader {
            TextInput::Ordinary(reader) => Self::Ordinary(VariantWalkerBase {
                reader, dictionary, ranges, driving_path,
            }),
            TextInput::Encoded(reader) => Self::Encoded { reader, ranges, driving_path },
        })
    }

    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        match self {
            Self::Ordinary(w) => w.getHeaderForVariants(),
            Self::Encoded { reader, .. } => reader.getHeader(),
        }
    }

    // Dispatch ordinary traversal once. Keep validated text and parsed
    // records in their native representation throughout each loop.
    pub(crate) fn traverse<S>(
        &mut self,
        state: &mut S,
        mut parsed: impl FnMut(&mut S, &VariantContext) -> HtsResult<()>,
        mut encoded: impl FnMut(&mut S, &str, &str, i32) -> HtsResult<()>,
    ) -> HtsResult<()> {
        use crate::variant_walker::native::overlaps_previous;
        use ruhtsjdk::htsjdk::samtools::util::Locatable;

        let (reader, ranges, path) = match self {
            Self::Ordinary(w) => return w.traverse(|v| parsed(state, &v)),
            Self::Encoded { reader, ranges, driving_path } => (reader, ranges, driving_path),
        };
        let failure = |e| crate::feature_interval_iterator_native::drivingRecordError(path.as_deref(), e);
        let mut previous = None;
        for i in 0..ranges.len().max(1) {
            let mut cursor = match ranges.get(i) {
                Some(region) => reader.query(region.getContig(), region.getStart(), region.getEnd()),
                None => reader.iterator(),
            }.map_err(failure)?;
            for row in cursor.by_ref() {
                let row = row.map_err(failure)?;
                if overlaps_previous(previous, &row) { continue; }
                let contig = row.getContig();
                let start = row.getStart();
                SimpleInterval::validatePositions(contig, start, row.getEnd())
                    .map_err(|e| Failure(3, e.to_string()))?;
                match &row {
                    VCFStreamRecord::Parsed(vc) => parsed(state, vc)?,
                    VCFStreamRecord::ReferenceBlock { line, .. } => {
                        let contig = contig.ok_or_else(|| internal("Missing contig in validated text"))?;
                        encoded(state, line, contig, start)?;
                    }
                }
            }
            cursor.close();
            previous = ranges.get(i);
        }
        Ok(())
    }

    pub(crate) fn close(self) -> HtsResult<()> {
        match self {
            Self::Ordinary(w) => w.close(),
            Self::Encoded { mut reader, .. } => reader.close().map_err(user),
        }
    }
}
