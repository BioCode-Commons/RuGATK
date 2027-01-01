//! Local GATKSparkTool initialization shared by count and flag statistics pipelines.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    main_program::ToolUsage,
    queryname_sam::scalarGATKPath,
    read_walker_native::{self, library, Filter},
    reads_spark_source::ReadsSparkSource,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    reference_spark_source::ReferenceSparkSource,
    reference_two_bit_spark_source::ReferenceTwoBitSparkSource,
    reference_window_functions::{IdentityFunction, IDENTITY_FUNCTION},
    required_interval_argument_collection::resolveIntervals,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMSequenceDictionary, ValidationStringency},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, fs::File, io::Write, path::Path, process::ExitCode};

// GATKSparkTool declares a Long, then ReadsSparkSource narrows it to
// a Java int before creating the underlying alignment reader.
pub(crate) fn bamPartitionSplitSize(args: &ParsedArguments) -> HtsResult<i32> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let Some(raw) = args.get("bam-partition-size") else {
        return Ok(0);
    };
    let bad = || {
        Failure(1,format!(
        "Argument bam-partition-size has a bad value: {raw}. Failure constructing 'Long' from the string '{raw}'."
    ))
    };
    let mut normalized = String::new();
    let value = if raw.is_ascii() {
        raw
    } else {
        for unit in raw.encode_utf16() {
            if unit <= 127 {
                normalized.push(unit as u8 as char);
            } else {
                let digit = parseInt(&JStr::from_slice(&[unit])).map_err(|_| bad())?;
                normalized.push((b'0' + digit as u8) as char);
            }
        }
        normalized.as_str()
    };
    Ok(value.parse::<i64>().map_err(|_| bad())? as i32)
}

pub(crate) struct GATKSparkTool<'a> {
    pub(crate) reads: Option<ReadsSparkSource>,
    pub(crate) intervals: Option<Vec<SimpleInterval>>,
    pub(crate) unmapped: bool,
    pub(crate) workers: usize,
    pub(crate) javaSerializer: bool,
    pub(crate) filters: Vec<(Filter<'a>, bool)>,
}

/// Inputs for a reference pipeline that uses only the optional alignment
/// header. The caller owns the bound path for the lifetime of the source.
pub(crate) struct ReferenceSparkInputs<'p> {
    pub(crate) reference: Option<ReferenceMultiSparkSource<'p, IdentityFunction>>,
    pub(crate) reads: Option<ReadsSparkSource>,
}

struct CounterPaths<'a> {
    input: HtsPath,
    reference: Option<HtsPath>,
    policy: ValidationStringency,
    verbosity: Option<ruhtsjdk::htsjdk::samtools::util::LogLevel>,
    temp: Option<crate::gatk_path::GATKPath<'a>>,
    retries: i32,
    splitSize: i32,
}

// GATKSparkTool binds the numeric writer options before resolving plugins,
// even for counters and metrics that do not create a reads sink.
fn bindReadOnlyOptions(args: &ParsedArguments) -> HtsResult<(i32, i32)> {
    use crate::flow_based_argument_collection_native::{integerArg, non_nullable};
    let retries = read_walker_native::bindReadRetries(args)?;
    integerArg(args, "num-reducers", 0)?;
    if args.get("bam-partition-size") == Some("null") {
        return Err(non_nullable("bam-partition-size"));
    }
    let splitSize = bamPartitionSplitSize(args)?;
    if args.get("splitting-index-granularity") == Some("null") {
        return Err(non_nullable("splitting-index-granularity"));
    }
    crate::reads_spark_sink::splittingIndexGranularity(args)?;
    Ok((retries, splitSize))
}

#[cold]
fn printMetricsUsage(tool: &str, resolved: Option<&ParsedArguments>) {
    let Some(usage) = ToolUsage::from_pages(tool) else { return };
    if let Some(args) = resolved {
        let defaults = if tool == "CollectInsertSizeMetricsSpark" {
            crate::insert_size_metrics_collector::getDefaultReadFilters()
        } else {
            &[]
        };
        usage.print_filter_usage(args, |name| defaults.contains(&name));
    } else {
        usage.print_parse_error_usage();
    }
}

impl<'a> CounterPaths<'a> {
    fn bind(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        use crate::read_input_argument_collection::{bindReadValidationStringency, BoundReadPaths};
        let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
        // Omitted means GATK's SILENT. With an explicit clear, Disq skips
        // the setter and keeps SamReaderFactory.makeDefault()'s policy.
        let policy = bindReadValidationStringency(args)?
            .unwrap_or(ValidationStringency::DEFAULT_STRINGENCY);
        let sources = BoundReadPaths::bindRequiredInputs(args)?;
        let reference = crate::reference_input_argument_collection::referenceSpecifier(
            scalarGATKPath(args, "reference"),
        )?;
        // The counter still converts inherited options before checking the
        // temporary path, explicit indices and missing required arguments.
        let (retries, splitSize) = bindReadOnlyOptions(args)?;
        let temp = crate::gatk_path::GATKPath::fromArguments(args, "tmp-dir")?;
        BoundReadPaths::bindIndices(args)?;
        // Barclay warns about discarded collection values before the
        // command installs its logging threshold. A cleared required
        // input has already failed in bindRequiredInputs.
        for warning in &args.warnings {
            eprintln!("WARN  NamedArgumentDefinition - {warning}");
        }
        // Check multiple inputs at initializeReads, after loading the reference.
        let input = sources.into_iter().next().ok_or_else(|| {
            Failure(1, "Argument input was missing: Argument 'input' is required".into())
        })?;
        crate::reads_spark_sink::validateShardOptions(args)?;
        Ok(Self { input, reference, policy, verbosity, temp, retries, splitSize })
    }

    fn start(&self, tool: &str, run: impl FnOnce() -> HtsResult<()>) -> HtsResult<()> {
        crate::logging_utils::withBoundVerbosity(self.verbosity, || {
            let _ = crate::command_line_program_native::checkedBoundTempPath(
                self.temp.as_ref().map(crate::gatk_path::GATKPath::asHtsPath),
                crate::logging_utils::warnEnabled().then_some(tool),
            )?;
            if self.retries < 0 {
                return Err(Failure(3, "java.lang.IllegalArgumentException: maxRetries must be >= 0".into()));
            }
            run()
        })
    }
}

/// Argument values that have to survive once the reads are consumed.
pub(crate) struct CycleChart<'a> {
    pub(crate) output: &'a str,
    pub(crate) subtitle: String,
}

impl CycleChart<'_> {
    pub(crate) fn saveResults<K: ruhtsjdk::htsjdk::samtools::metrics::MetricHistogramKey>(
        chart: Option<Self>,
        metrics: &ruhtsjdk::htsjdk::samtools::metrics::MetricsFile<K>,
        args: &ParsedArguments,
        name: &'static str,
        script: &'static [u8],
    ) -> HtsResult<()> {
        use crate::r_script_executor::RScriptExecutor;
        // The metrics file is committed even if the subsequent R command fails.
        crate::metrics_utils::saveResults(metrics, args.get("output"))?;
        let Some(chart) = chart else { return Ok(()); };
        // All three Java saveResults methods check the histogram list itself.
        // A table with metrics rows but no histograms does not produce a chart.
        if metrics.getAllHistograms().is_empty() {
            if !matches!(args.get("verbosity"), Some("ERROR" | "FATAL" | "OFF")) {
                eprintln!("No valid bases found in input file.");
            }
            return Ok(());
        }
        let mut executor = RScriptExecutor::new();
        executor.addScript(name, script);
        executor.addArgs([
            args.get("output").ok_or("Missing metrics output")?.to_owned(),
            rupicard_jdk::java::io::file::absolute(Path::new(chart.output)).map_err(user)?,
            args.get("input").ok_or("Missing reads")?.to_owned(),
            chart.subtitle,
        ]);
        executor.exec(scalarGATKPath(args, "tmp-dir").map(Path::new))
            .map_err(RScriptExecutor::messageOnly)?;
        Ok(())
    }
}

impl<'a> GATKSparkTool<'a> {
    pub(crate) fn initializeReferenceInputs<'p>(
        context: &crate::spark_context_factory::LocalSparkContext,
        args: &ParsedArguments<'_>,
        referencePath: Option<&'p HtsPath>,
        inputs: &[HtsPath],
        policy: ValidationStringency,
    ) -> HtsResult<ReferenceSparkInputs<'p>> {
        let reference = referencePath.map(|path| ReferenceMultiSparkSource::new(path, IDENTITY_FUNCTION)).transpose()?;
        let dictionary = reference.as_ref().zip(referencePath).map(|(source, path)| {
            source.getReferenceSequenceDictionary(None)?.ok_or_else(|| user(format!(
                "Fasta dict file for reference {} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it.",
                path.getRawInputString()
            )))
        }).transpose()?;
        if inputs.len() > 1 {
            return Err(user("Sorry, we only support a single reads input for for this spark tool."));
        }
        // Header loading does not consume traversal splits or explicit index
        // operands. Their path/type construction belongs to argument binding.
        let reads = inputs.first().map(|input| ReadsSparkSource::withSource(
            input, policy.name(), reference.as_ref().map(|source| source.getReferencePath()), context.workers, 0, None,
        )).transpose()?;
        let intervalDictionary = dictionary.as_ref().or_else(|| reads.as_ref().map(|r| r.getHeader().getSequenceDictionary()));
        Self::initializeIntervals(args, intervalDictionary)?;
        if let (Some(dictionary), Some(reads)) = (&dictionary, &reads) {
            if args.get("disable-sequence-dictionary-validation") != Some("true") {
                validateDictionaries(
                    "reference", &sequences(dictionary)?,
                    "reads", &sequences(reads.getHeader().getSequenceDictionary())?, reads.isCram,
                )?;
            }
        }
        Ok(ReferenceSparkInputs { reference, reads })
    }

    pub(crate) fn cycleChart<'b>(&self, args: &'b ParsedArguments) -> Option<CycleChart<'b>> {
        let output = args.get("chart")?;
        let groups = self.reads.as_ref()?.getHeader().getReadGroups();
        let subtitle = match groups {
            [one] => one.getLibrary().unwrap_or_default().to_owned(),
            _ => String::new(),
        };
        Some(CycleChart { output, subtitle })
    }

    fn getReferenceWindowFunction() -> IdentityFunction {
        IDENTITY_FUNCTION
    }

    // Dictionary-only jobs do not require an indexed base lookup.
    pub(crate) fn initializeReference(spec: &HtsPath) -> HtsResult<(&Path, SAMSequenceDictionary)> {
        if ReferenceTwoBitSparkSource::isTwoBit(spec) {
            let path = spec.toPath().map_err(user)?;
            return Ok((path, ReferenceTwoBitSparkSource::dictionaryOnly(spec)?));
        }
        let source = ReferenceMultiSparkSource::fromFasta(spec, Self::getReferenceWindowFunction())?;
        let raw = spec.getRawInputString();
        let dict = source.getReferenceSequenceDictionary(None)?.ok_or_else(||user(format!(
            "Fasta dict file for reference {raw} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it."
        )))?;
        Ok((source.getReferencePath(), dict))
    }

    pub(crate) fn initializeIntervals(
        args: &ParsedArguments,
        dict: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<(Option<Vec<SimpleInterval>>, bool)> {
        let all = args.values("intervals");
        if all.is_empty() && !args.has("exclude-intervals") {
            return Ok((None, false));
        }
        let dictionary = dict.ok_or_else(||user("We require at least one input source that has a sequence dictionary (reference or reads) when intervals are specified"))?;
        let mapped = all
            .iter()
            .filter(|s| !s.eq_ignore_ascii_case("unmapped"))
            .map(String::as_str)
            .collect::<Vec<_>>();
        let unmapped = mapped.len() != all.len();
        let regions = if unmapped && mapped.is_empty() {
            Vec::new()
        } else {
            resolveIntervals(&mapped, args, dictionary)?
        };
        Ok((Some(regions), unmapped))
    }

    pub(crate) fn initializeInputs(
        context: &crate::spark_context_factory::LocalSparkContext,
        args: &'a ParsedArguments,
        defaults: &'static [&'static str],
    ) -> HtsResult<Self> {
        Self::initializeWithPaths(context, args, defaults, None, None)
    }

    fn initializeWithPaths(
        context: &crate::spark_context_factory::LocalSparkContext,
        args: &'a ParsedArguments,
        defaults: &'static [&'static str],
        bound: Option<&CounterPaths<'_>>,
        metricsSplitSize: Option<i32>,
    ) -> HtsResult<Self> {
        let splitSize = match bound.map(|paths| paths.splitSize).or(metricsSplitSize) {
            Some(n) => n,
            None => bamPartitionSplitSize(args)?,
        };
        let filters = match bound {
            Some(_) => read_walker_native::sam::sparkFiltersWithStringency(args, defaults, None)?,
            None => read_walker_native::sam::spark_filters(args, defaults)?,
        };
        let workers = context.workers;
        let unbound;
        let source = if let Some(paths) = bound {
            paths.reference.as_ref()
        } else {
            unbound = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
            unbound.as_ref()
        };
        let (path, reference) = match source {
            Some(spec) => {
                let (path, dict) = Self::initializeReference(spec)?;
                (Some(path), Some(dict))
            }
            None => (None, None),
        };
        if args.values("input").len() > 1 {
            return Err(user(
                "Sorry, we only support a single reads input for for this spark tool.",
            ));
        }
        let reads = if let Some(paths) = bound {
            // Disq receives the input path alone. Barclay constructs every
            // --read-index operand, but the Spark reader discovers its index.
            Some(ReadsSparkSource::withSource(&paths.input, paths.policy.name(), path, workers, splitSize, None)?)
        } else {
            args.get("input")
                .map(|input| ReadsSparkSource::new(input, args, path, workers, splitSize))
                .transpose()?
        };
        let referenceDictionary = reference.as_ref();
        let readsDictionary = reads
            .as_ref()
            .map(|r| r.getHeader().getSequenceDictionary());
        let (intervals, unmapped) =
            Self::initializeIntervals(args, referenceDictionary.or(readsDictionary))?;
        if let (Some(reference), Some(bam)) = (referenceDictionary, readsDictionary) {
            if args.get("disable-sequence-dictionary-validation") != Some("true") {
                validateDictionaries(
                    "reference",
                    &sequences(reference)?,
                    "reads",
                    &sequences(bam)?,
                    reads.as_ref().is_some_and(|r| r.isCram),
                )?;
            }
        }
        Ok(Self {
            reads,
            intervals,
            unmapped,
            workers,
            javaSerializer: context.javaSerializer,
            filters,
        })
    }
}

pub(crate) fn createFile(output: &str) -> HtsResult<File> {
    let spec = HtsPath::new(output).map_err(user)?;
    let path = spec.toPath().map_err(user)?;
    File::create(path).map_err(|e| {
        let text = e.to_string();
        let message = text.split(" (os error ").next().unwrap_or(&text);
        user(format!(
            "Could not create file at path:{output} due to {} ({message})",
            path.display()
        ))
    })
}

// These four tools call println on stdout before opening the optional file.
// Both PrintStreams record write errors internally and never checkError().
// Opening the file itself can still throw CouldNotCreateOutputFile.
fn writeResult(result: &str, output: Option<&str>) -> HtsResult<()> {
    let _ = writeln!(std::io::stdout().lock(), "{result}");
    if let Some(output) = output.filter(|&value| value != "null") {
        // The Spark counters declare String, so BucketUtils passes even
        // file: URLs to FileOutputStream as literal names without decoding.
        let mut out = crate::bucket_utils_native::createFile(output)?;
        let _ = out.write_all(result.as_bytes());
    }
    Ok(())
}

fn instanceMain(tool: &str, argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    execute(tool, argv, false, None)
}

pub(crate) fn run_reads_stage(tool: &str, argv: &[String]) -> HtsResult<()> {
    execute(tool, argv, true, None)
}

pub(crate) fn validate_args(tool: &str, argv: &[String]) -> HtsResult<bool> {
    let mut valid = false;
    execute(tool, argv, false, Some(&mut valid))?;
    Ok(valid)
}

fn execute(tool: &str, argv: &[impl AsRef<OsStr>], reads_pipeline: bool, validation: Option<&mut bool>) -> HtsResult<()> {
    let raw = argv
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let printVariants = tool == "PrintVariantsSpark";
    let readCounter = match tool {
        "CountReadsSpark" => Some(ToolUsage::CountReadsSpark),
        "CountBasesSpark" => Some(ToolUsage::CountBasesSpark),
        "FlagStatSpark" => Some(ToolUsage::FlagStatSpark),
        _ => None,
    };
    let variants = printVariants || tool == "CountVariantsSpark";
    let yieldMetrics = tool == "CollectQualityYieldMetricsSpark";
    let insertMetrics = tool == "CollectInsertSizeMetricsSpark";
    let multiple = tool == "CollectMultipleMetricsSpark";
    let collectorMetrics = yieldMetrics || insertMetrics || multiple;
    let pileup = tool == "PileupSpark";
    let compare = tool == "CompareDuplicatesSpark";
    let revert = tool == "RevertSamSpark";
    let mark = tool == "MarkDuplicatesSpark";
    let extract = tool == "ExtractOriginalAlignmentRecordsByNameSpark";
    let metadata = tool == "CalcMetadataSpark";
    let findEvidence = tool == "FindBreakpointEvidenceSpark";
    let svEvidence = tool == "ExtractSVEvidenceSpark" || findEvidence;
    let bqsr = tool == "ApplyBQSRSpark";
    let pipeline = tool == "BQSRPipelineSpark";
    let recalibrate = pipeline || tool == "BaseRecalibratorSpark";
    let writesReads =
        pipeline || bqsr || extract || mark || compare || revert || matches!(tool, "PrintReadsSpark" | "SortSamSpark");
    let chartMetrics = matches!(
        tool,
        "MeanQualityByCycleSpark"
            | "QualityScoreDistributionSpark"
            | "CollectBaseDistributionByCycleSpark"
    );
    let metrics = collectorMetrics || chartMetrics;
    let mut specs = Vec::new();
    if recalibrate {
        specs.extend(crate::base_recalibrator_spark::ARGUMENTS);
        specs.extend(crate::recalibration_arguments::ARGUMENTS);
    }
    if bqsr {
        specs.extend(crate::apply_bqsr_spark::ARGUMENTS);
        specs.extend(crate::apply_bqsr_arguments::ARGUMENTS);
    }
    if bqsr || pipeline {
        specs.extend(crate::apply_bqsr_unique_arguments::ARGUMENTS);
    }
    if yieldMetrics {
        specs.extend(crate::quality_yield_metrics_argument_collection::ARGUMENTS);
    }
    if insertMetrics {
        specs.extend(crate::insert_size_metrics_argument_collection::ARGUMENTS);
    }
    if multiple {
        specs.extend(crate::collect_multiple_metrics_spark::ARGUMENTS);
    }
    if metadata {
        specs.push(Spec::new("write-as-binary", "", true, false));
        specs.extend(crate::reads_spark_sink::ARGUMENTS);
    }
    #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
    if findEvidence {crate::find_breakpoint_evidence_spark::assembly::extendArguments(&mut specs);}
    if svEvidence {
        specs.extend(crate::structural_variation_discovery_arguments::ARGUMENTS);
        specs.extend(crate::reads_spark_sink::ARGUMENTS);
    }
    if writesReads || readCounter.is_some() || metrics {
        specs.extend(crate::reads_spark_sink::ARGUMENTS);
    }
    if pileup {
        specs.extend(crate::pileup_spark::ARGUMENTS);
    }
    if compare {
        specs.extend(crate::compare_duplicates_spark::ARGUMENTS);
    }
    if revert {
        specs.extend(crate::revert_sam_spark::ARGUMENTS);
    }
    if extract {
        specs.extend(crate::extract_original_alignment_records_by_name_spark::ARGUMENTS);
    }
    if mark {
        specs.extend(crate::mark_duplicates_spark::ARGUMENTS);
        specs.extend(crate::mark_duplicates_spark_arguments::ARGUMENTS);
        specs.extend(crate::optical_duplicates_arguments::ARGUMENTS);
    }
    if tool == "SortSamSpark" || revert {
        specs.push(Spec::new("sort-order", "SO", false, false));
    }
    if printVariants {
        specs.extend(crate::variant_walker_spark::ARGUMENTS);
    }
    if chartMetrics {
        let (aligned, pf) = crate::metrics_collector_spark_tool::filterNames(tool);
        specs.extend([
            Spec::new("chart", "C", false, false),
            Spec::new(aligned, "A", true, false),
            Spec::new(pf, "F", true, false),
        ]);
        if tool == "QualityScoreDistributionSpark" {
            specs.push(Spec::new("includeNoCalls", "NC", true, false));
        }
    }
    if variants {
        specs.push(Spec::new("variant", "V", false, false).required());
    }
    for mut spec in read_walker_native::ARGS.iter().copied() {
        if readCounter.is_some() && matches!(spec.name, "input" | "read-index" | "reference") {
            spec.taggable = true;
            // Validate required inputs after constructing discarded groups.
            spec.required = false;
        }
        if spec.name == "tmp-dir" {
            spec.taggable = true;
        }
        if recalibrate && spec.name == "reference" {
            spec.required = true;
        }
        if (svEvidence || metadata || pileup || printVariants || writesReads && !revert && !compare || recalibrate)
            && spec.name == "output"
        {
            spec.required = true;
        }
        if collectorMetrics && spec.name == "output" {
            continue;
        }
        if matches!(
            spec.name,
            "disable-bam-index-caching"
                | "add-output-sam-program-record"
                | "add-output-vcf-command-line"
        ) {
            continue;
        }
        if variants
            && matches!(
                spec.name,
                "read-filter"
                    | "inverted-read-filter"
                    | "disable-read-filter"
                    | "disable-tool-default-read-filters"
                    | "minimum-mapping-quality"
                    | "maximum-mapping-quality"
            )
        {
            continue;
        }
        if (variants || chartMetrics || multiple) && spec.name == "input" {
            spec.required = false;
        }
        specs.push(spec);
    }
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend([
        Spec::new(crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME, "", false, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
    ]);
    if writesReads {
        specs.push(Spec::new("use-jdk-deflater", "jdk-deflater", true, false));
    }
    if !variants {
        specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    }
    let _config = if readCounter.is_some() || metrics {
        use crate::standard_argument_definitions as names;
        // Counters and metrics inherit GATKSparkTool's writer flags even for
        // plain text reports. No read sink is created or umask changed.
        specs.extend([
            Spec::new("help", "h", true, true),
            Spec::new(names::CREATE_OUTPUT_VARIANT_INDEX_LONG_NAME, names::CREATE_OUTPUT_VARIANT_INDEX_SHORT_NAME, true, false),
            Spec::new(names::ADD_OUTPUT_VCF_COMMANDLINE, names::ADD_OUTPUT_VCF_COMMANDLINE, true, false),
            Spec::new(names::GATK_CONFIG_FILE_OPTION, "", false, false),
            Spec::new(names::NIO_MAX_REOPENS_LONG_NAME, names::NIO_MAX_REOPENS_SHORT_NAME, false, false),
            Spec::new(names::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME, "", false, false),
            Spec::new(names::USE_JDK_DEFLATER_LONG_NAME, names::USE_JDK_DEFLATER_SHORT_NAME, true, false),
        ]);
        let config = crate::config_factory_native::initializeReadConfigurations(&raw)?;
        if let Some(names) = crate::config_factory_native::restrictedReadFilters() {
            specs.retain(|arg| read_walker_native::filter_options::native::isAvailable(&names, arg.name));
        }
        Some(config)
    } else {
        None
    };
    let parser = CommandLineArgumentParser::new(&specs);
    let args = parser.parseArguments(&raw)
        .inspect_err(|err| {
            if validation.is_some() { return; }
            if let Some(usage) = readCounter {
                usage.print_parse_error_usage();
            } else if metrics {
                // Only a missing required operand occurs after plugin resolution.
                // Inspect direct options without expanding or reopening argument files.
                let resolved = err.class_name.ends_with("$MissingArgument")
                    .then(|| parser.parseOptionSet(&raw).unwrap_or_default());
                printMetricsUsage(tool, resolved.as_ref());
            }
        })
        .map_err(|e| Failure(1, e.message))?;
    let metricsSplitSize = if metrics && args.get("help") != Some("true") && args.get("version") != Some("true") {
        let (_, splitSize) = bindReadOnlyOptions(&args).inspect_err(|_| {
            if validation.is_none() { printMetricsUsage(tool, None); }
        })?;
        crate::reads_spark_sink::validateShardOptions(&args).inspect_err(|_| {
            if validation.is_none() { printMetricsUsage(tool, Some(&args)); }
        })?;
        Some(splitSize)
    } else {
        None
    };
    // Argument files can request help before any input is bound or a local
    // Spark context is created. Never open a reader for these requests.
    if let Some(valid) = validation {
        if args.get("help") == Some("true") || args.get("version") == Some("true") { return Ok(()); }
        if readCounter.is_some() { CounterPaths::bind(&args)?; }
        if mark { crate::mark_duplicates_spark::customCommandLineValidation(&args)?; }
        if recalibrate { crate::recalibration_arguments::RecalibrationArgumentCollection::new(&args)?; }
        if pipeline { crate::apply_bqsr_unique_arguments::ApplyBQSRUniqueArgumentCollection::new(&args)?; }
        if bqsr { crate::apply_bqsr_arguments::ApplyBQSRArgumentCollection::new(&args)?; }
        if metricsSplitSize.is_none() { bamPartitionSplitSize(&args)?; }
        *valid = true;
        return Ok(());
    }
    let bound = if let Some(usage) = readCounter {
        if usage.handle_special_arguments(&args)? {
            return Ok(());
        }
        Some(CounterPaths::bind(&args).inspect_err(|error| {
            read_walker_native::sam::ReadToolOptions::binding_error(&args, usage, error)
        })?)
    } else {
        crate::command_line_program_native::checkTempDir(scalarGATKPath(&args, "tmp-dir"))?;
        None
    };
    if chartMetrics && args.has("chart") {
        crate::script_executor::ScriptExecutor::checkIfRunningInGatkLiteDocker(
            "Generating a chart file requires R, which is not available in the GATK Lite Docker image."
        ).map_err(crate::r_script_executor::RScriptExecutor::messageOnly)?;
    }
    // Apply the same inflater policy while reading headers and records,
    // then restore the embedding application's configuration.
    let _inflater = if writesReads {
        Some(rupicard_core::helpers::hts_records::native_inflater(
            args.get("use-jdk-inflater") == Some("true"),
        ).map_err(|error| Failure(3, error.to_string()))?)
    } else {
        None
    };
    let program = crate::spark_command_line_program::SparkCommandLineProgram::new(tool, &args);
    let run = || program.doWorkWithProperties(&args, |properties| {
        let mask = if writesReads {
            crate::reads_spark_sink::takeUMask(properties)?
        } else {
            None
        };
        let limit = if collectorMetrics {
            crate::spark_context_factory::SparkContextFactory::takeMetricsResultSize(properties)?
        } else {
            None
        };
        Ok((mask, limit))
    }, |context, (mask, limit)| {
        let initialize = |defaults| GATKSparkTool::initializeWithPaths(context, &args, defaults, bound.as_ref(), metricsSplitSize);
        if recalibrate {
            let options = crate::recalibration_arguments::RecalibrationArgumentCollection::new(&args)?;
            if pipeline {
                let settings = crate::reads_spark_sink::validateOutput(&args, mask)?;
                let apply = crate::apply_bqsr_unique_arguments::ApplyBQSRUniqueArgumentCollection::new(&args)?;
                let ctx = initialize(&["WellformedReadFilter"])?;
                return crate::bqsr_pipeline_spark::runTool(ctx, &args, settings, options, apply);
            }
            let ctx = initialize(crate::base_recalibrator_spark::getDefaultReadFilters())?;
            return crate::base_recalibrator_spark::runTool(ctx,&args,options);
        }
        if printVariants {
            return crate::variant_walker_spark::runPipeline(&args, context.maxTaskFailures);
        }
        if metadata {
            crate::reads_spark_sink::validateArguments(&args)?;
            let ctx = initialize(&["WellformedReadFilter"])?;
            return crate::calc_metadata_spark::runTool(ctx, &args);
        }
        if svEvidence {
            crate::reads_spark_sink::validateArguments(&args)?;
            let params = crate::structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection::new(&args)?;
            let ctx = initialize(&["WellformedReadFilter"])?;
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            if findEvidence {return crate::find_breakpoint_evidence_spark::assembly::runTool(context,ctx,&args,params);}
            return crate::extract_sv_evidence_spark::runTool(context, ctx, &args, params);
        }
        if writesReads {
            let sort = tool == "SortSamSpark";
            let settings = crate::reads_spark_sink::validateOutput(&args, mask)?;
            if bqsr {
                let options = crate::apply_bqsr_arguments::ApplyBQSRArgumentCollection::new(&args)?;
                let ctx = initialize(&["WellformedReadFilter"])?;
                return crate::apply_bqsr_spark::runTool(ctx, &args, settings, options);
            }
            if extract {
                let ctx = initialize(&["WellformedReadFilter"])?;
                return crate::extract_original_alignment_records_by_name_spark::runTool(
                    ctx, &args, settings,
                );
            }
            if mark {
                let options = if reads_pipeline {
                    crate::mark_duplicates_spark::Options::for_reads_pipeline(&args)?
                } else {
                    crate::mark_duplicates_spark::customCommandLineValidation(&args)?
                };
                let textOrCram = args.get("input").is_some_and(|raw| {
                    HtsPath::new(raw).is_ok_and(|path| path.isSam() || path.isCram())
                });
                if args.values("input").len() > 1 || textOrCram {
                    return crate::mark_duplicates_spark::runMultipleInputs(&context, &args, settings, options);
                }
                let ctx = initialize(if reads_pipeline {
                    &["WellformedReadFilter"]
                } else {
                    crate::mark_duplicates_spark::getDefaultReadFilters()
                })?;
                return crate::mark_duplicates_spark::runTool(ctx, &args, settings, options);
            }
            if compare {
                let ctx = initialize(
                    crate::compare_duplicates_spark::getDefaultReadFilters(),
                )?;
                return crate::compare_duplicates_spark::runTool(ctx, &args, settings);
            }
            if revert {
                crate::revert_sam_spark::customCommandLineValidation(&args)?;
                let ctx = initialize(
                    crate::revert_sam_spark::getDefaultReadFilters(),
                )?;
                return crate::revert_sam_spark::runTool(ctx, &args, settings);
            }
            if sort {
                let ctx = initialize(
                    crate::sort_sam_spark::getDefaultReadFilters(),
                )?;
                return crate::sort_sam_spark::runTool(ctx, &args, settings);
            }
            let ctx = initialize(&["WellformedReadFilter"])?;
            return crate::print_reads_spark::runTool(ctx, &args, settings);
        }
        if multiple {
            let selection = crate::collect_multiple_metrics_spark::getCollectorsToRun(&args)?;
            let ctx = initialize(&["WellformedReadFilter"])?;
            return crate::collect_multiple_metrics_spark::runTool(ctx, &args, selection, limit);
        }
        if insertMetrics {
            let input = crate::collect_insert_size_metrics_spark::getInputArguments(&args)?;
            let defaults = crate::insert_size_metrics_collector::getDefaultReadFilters();
            let ctx = initialize(defaults)?;
            return crate::collect_insert_size_metrics_spark::runTool(ctx, &args, input, limit);
        }
        let defaults = match tool {
            "PileupSpark" => crate::pileup_spark::getDefaultReadFilters(),
            _ if chartMetrics => &["AllowAllReadsReadFilter"],
            "CollectQualityYieldMetricsSpark" => {
                crate::collect_quality_yield_metrics_spark::getDefaultReadFilters()
            }
            "CountReadsSpark" => crate::count_reads_spark::DEFAULT_READ_FILTERS,
            "CountBasesSpark" | "FlagStatSpark" => &["WellformedReadFilter"],
            _ => &[],
        };
        let ctx = initialize(defaults)?;
        if readCounter.is_some() {
            read_walker_native::filter_options::native::checkResolvedInstances(&args)?;
        }
        let result = match tool {
            "PileupSpark" => return crate::pileup_spark::processAlignments(ctx, &args),
            "QualityScoreDistributionSpark" => {
                return crate::quality_score_distribution_spark::runTool(ctx, &args)
            }
            "MeanQualityByCycleSpark" => {
                return crate::mean_quality_by_cycle_spark::runTool(ctx, &args)
            }
            "CollectBaseDistributionByCycleSpark" => {
                return crate::collect_base_distribution_by_cycle_spark::runTool(ctx, &args)
            }
            "CollectQualityYieldMetricsSpark" => {
                return crate::collect_quality_yield_metrics_spark::runTool(ctx, &args, limit)
            }
            "CountReadsSpark" => crate::count_reads_spark::runTool(ctx)?.to_string(),
            "CountBasesSpark" => crate::count_bases_spark::runTool(ctx)?.to_string(),
            "CountVariantsSpark" => crate::count_variants_spark::runTool(ctx, &args)?.to_string(),
            "FlagStatSpark" => crate::flag_stat_spark::runTool(ctx)?,
            _ => return Err(Failure(69, "Unsupported Spark tool.".into())),
        };
        writeResult(&result, args.get("output"))
    });
    match bound.as_ref() {
        Some(paths) => paths.start(tool, run),
        None => run(),
    }
}

pub(crate) fn run_os(tool: &str, args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(tool, args))
}
