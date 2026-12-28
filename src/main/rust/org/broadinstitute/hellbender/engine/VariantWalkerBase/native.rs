//! Local single-driver variant traversal, validation and VCF writer setup.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::sequences,
    queryname_sam::{exception, getCommandLineWithPlugins, run_cli_with_setup},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::{checkIndex, resolveIntervals},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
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
            VCFReader, VCFSimpleHeaderLine,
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
    Spec::new("tmp-dir", "", false, true),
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
    let outputMode = (tool == "FilterAlignmentArtifacts")
        .then_some(("variant-output-filtering", None));
    for (name, default) in options.iter().copied().chain([("variant", None)]).chain(outputMode) {
        if !args.has(name) {
            defaults.push((name, default));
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
                "output" if tool == "FilterAlignmentArtifacts" => {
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
                "snp-calibration-sensitivity-threshold" | "indel-calibration-sensitivity-threshold"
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
                "max-gaussians" | "max-negative-gaussians" | "max-iterations" | "k-means-iterations"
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
    defaults.extend([
        ("intervals", None), ("exclude-intervals", None), ("interval-set-rule", Some("UNION")),
        ("interval-padding", Some("0")), ("interval-exclusion-padding", Some("0")),
        ("interval-merging-rule", Some("ALL")), ("read-validation-stringency", Some("SILENT")),
        ("input", None), ("read-index", None), ("reference", None), ("sequence-dictionary", None), ("seconds-between-progress-updates", Some("10.0")),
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

pub(crate) struct VariantWalkerBase {
    reader: VCFFileReader,
    dictionary: Option<SAMSequenceDictionary>,
    ranges: Vec<SimpleInterval>,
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
        Self::openWithDictionary(args, resources, Some(DRIVING_VARIANT_FILE), None, reader_error, Self::defaultDictionary)
    }

    // MultiVariantWalker constructs FeatureInput(path), even for a single -V.
    pub(crate) fn newMulti(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
    ) -> HtsResult<Self> {
        Self::openWithDictionary(args, resources, None, None, |_, e| user(e), Self::defaultDictionary)
            .map(|(walker, _)| walker)
    }

    fn defaultDictionary(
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
        Self::openWithDictionary(args, resources, Some(DRIVING_VARIANT_FILE), master, |_, e| user(e), best)
            .map(|(walker, _)| walker)
    }

    fn openWithDictionary(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        drivingName: Option<&str>,
        master: Option<&SAMSequenceDictionary>,
        reader_error: fn(&std::path::Path, std::io::Error) -> Failure,
        best: impl Fn(Option<&SAMSequenceDictionary>, Option<&SAMSequenceDictionary>)
            -> HtsResult<Option<SAMSequenceDictionary>>,
    ) -> HtsResult<(Self, Option<ReferenceContext>)> {
        let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
        let reference = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?
            .map(ReferenceContext::new).transpose()?;
        Self::openVariantTracks(args, resources, drivingName, master, reader_error, best, reference, None)
    }

    /// The reads are optional GATKTool inputs, not another driving source.
    /// Open them between the reference and the variant tracks, retain the
    /// readers through traversal and never iterate their records here.
    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn newWithReadHeaders<'a>(
        args: &'a ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        master: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<(Self, Option<ReferenceContext>, Option<crate::read_walker_native::ReadsPathDataSource<'a>>)> {
        let spec = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
        let path = spec.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
        let reference = path.map(ReferenceContext::new).transpose()?;
        let reads = if args.values("input").is_empty() {
            None
        } else {
            if args.get("read-validation-stringency") == Some("null") {
                return Err(exception("java.lang.IllegalArgumentException", "null validationStringency not allowed"));
            }
            Some(crate::read_walker_native::ReadsPathDataSource::new(args, path)?)
        };
        let header = reads.as_ref().map(|r| (r.getHeader().getSequenceDictionary(), r.has_cram));
        let (walker, reference) = Self::openVariantTracks(
            args, resources, Some(DRIVING_VARIANT_FILE), master, |_, e| user(e),
            |driving, reference| Self::defaultDictionary(
                driving, master.or(reference).or_else(|| header.map(|(dictionary, _)| dictionary)),
            ),
            reference, header,
        )?;
        Ok((walker, reference, reads))
    }

    #[allow(clippy::too_many_arguments)]
    fn openVariantTracks(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        drivingName: Option<&str>,
        master: Option<&SAMSequenceDictionary>,
        reader_error: fn(&std::path::Path, std::io::Error) -> Failure,
        best: impl Fn(Option<&SAMSequenceDictionary>, Option<&SAMSequenceDictionary>)
            -> HtsResult<Option<SAMSequenceDictionary>>,
        reference: Option<ReferenceContext>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
    ) -> HtsResult<(Self, Option<ReferenceContext>)> {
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
        let name = args.values("variant").first().unwrap().as_str();
        let input = HtsPath::new(name).map_err(user)?;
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
        let path = input.toPath().map_err(user)?;
        if !path.try_exists().map_err(user)? {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", input.getURI())));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(|e| reader_error(path, e))?;
        let indexed = reader.isQueryable().map_err(user)?;
        checkIndex(name, drivingName.or(tag), indexed)?;
        let variantDictionary = crate::feature_data_source_native::variant_track::dictionaryForVariants(
            reader.getHeader().getSequenceDictionary().map_err(user)?,
            indexed.then_some(&input),
        )?;
        let context = reference;
        let reference = context.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let hasIntervals = args.has("intervals") || args.has("exclude-intervals");
        // Interval resolution calls the override before dictionary validation.
        // With no intervals, a master/feature mismatch takes precedence.
        let select = || best(variantDictionary.as_ref(), reference);
        let mut selected = None;
        let ranges = if hasIntervals {
            selected = Some(select()?);
            let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
            let ranges = resolveIntervals(&specs, args, selected.as_ref().and_then(Option::as_ref)
                .ok_or_else(|| user("No sequence dictionary available"))?)?;
            if !indexed {
                return Err(user(format!("Input {name} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
            }
            ranges
        } else { Vec::new() };
        let mut features = Vec::new();
        if validate {
            for resource in resources {
                if let Some(d) = resource.getSequenceDictionary()? {
                    features.push(sequences(&d)?);
                }
            }
            if let Some(d) = &variantDictionary { features.push(sequences(d)?); }
            if let Some((dict, has_cram)) = reads {
                // CRAM requires supersets for the master/reference/read
                // comparisons. Preserve GATKTool's error precedence before
                // resolving the final writer dictionary.
                let mut headers = crate::gatk_tool_native::InputHeaders::forVariantWalker(master, reference)?;
                headers.reads = Some(sequences(dict)?);
                headers.has_cram = has_cram;
                let refs = features.iter().map(Vec::as_slice).collect::<Vec<_>>();
                let driving = variantDictionary.as_ref().and_then(|_| refs.last().copied());
                headers.validate_sequence_dictionaries(driving, &refs)?;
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
        if validate && reads.is_none() {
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
        Ok((Self { reader, dictionary, ranges }, context))
    }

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

    #[cfg(feature = "gkl-bgzf")]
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
            builder.setReferenceDictionary(dictionary.take()).setOption(Options::INDEX_ON_THE_FLY);
        }
        if enabled(args, "sites-only-vcf-output", false) { builder.setOption(Options::DO_NOT_WRITE_GENOTYPES); }
        if enabled(args, "lenient", false) { builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER); }
        builder.setCreateMD5(enabled(args, "create-output-variant-md5", false));
        #[cfg(feature = "gkl-bgzf")]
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

    /// Use the same bounded lookahead as FeatureIntervalIterator without
    /// copying the interval list to acquire a mutable reader.
    pub(crate) fn traverseWithReadAhead(
        &mut self,
        apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        crate::feature_interval_iterator_native::traverseVariants(&mut self.reader, &self.ranges, apply)
    }

    pub(crate) fn traverse(
        &mut self,
        mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let ranges = &self.ranges;
        for i in 0..ranges.len().max(1) {
            let mut cursor = match ranges.get(i) {
                Some(region) => self.reader.query(region.getContig(), region.getStart(), region.getEnd()),
                None => self.reader.iterator(),
            }.map_err(user)?;
            for row in cursor.by_ref() {
                let vc = row.map_err(user)?;
                if i > 0 {
                    let prev = &ranges[i-1];
                    if prev.getContig() == vc.getContig() && prev.getStart() <= vc.getEnd()
                        && prev.getEnd() >= vc.getStart() { continue; }
                }
                apply(vc)?;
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

pub(crate) fn run_cli_with_plugins<T>(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> ExitCode {
    let mut options = specific.to_vec();
    // Reference-dependent walkers may supply a required reference argument.
    options.extend(OPTIONS.iter().filter(|opt| !specific.iter().any(|s| s.name==opt.name)).copied());
    run_cli_with_setup(args, &options, crate::gkl_bgzf::Level::Launcher, setup, |parsed, _, state| {
        crate::command_line_program_native::withVerbosity(parsed.get("verbosity"), || {
            for warning in &parsed.warnings {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
            execute(parsed, state)
        })
    })
}


impl VariantWalkerBase {
    pub(crate) fn drivingReader(&mut self) -> &mut VCFFileReader {
        &mut self.reader
    }
    pub(crate) fn drivingReaderWithIntervals(&mut self) -> (&mut VCFFileReader, &[SimpleInterval]) {
        (&mut self.reader, &self.ranges)
    }
    pub(crate) fn installMergedDictionary(&mut self, dictionary: SAMSequenceDictionary) {
        self.dictionary = Some(dictionary);
    }
}
