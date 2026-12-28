//! Local GATKSparkTool initialization shared by count and flag statistics pipelines.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    read_walker_native::{self, library, Filter},
    reads_spark_source::ReadsSparkSource,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    reference_spark_source::ReferenceSparkSource,
    reference_two_bit_spark_source::ReferenceTwoBitSparkSource,
    reference_window_functions::{IdentityFunction, IDENTITY_FUNCTION},
    required_interval_argument_collection::collectionWithFiles,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, fs::File, io::Write, path::Path, process::ExitCode};

// GATKSparkTool declares a Long, then ReadsSparkSource narrows it to
// a Java int before creating the underlying alignment reader.
pub(crate) fn bamPartitionSplitSize(args: &ParsedArguments) -> HtsResult<i32> {
    Ok(bamPartitionSize(args)? as i32)
}

fn bamPartitionSize(args: &ParsedArguments) -> HtsResult<i64> {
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
    value.parse::<i64>().map_err(|_| bad())
}

pub(crate) struct GATKSparkTool<'a> {
    pub(crate) reads: Option<ReadsSparkSource>,
    pub(crate) intervals: Option<Vec<SimpleInterval>>,
    pub(crate) unmapped: bool,
    pub(crate) workers: usize,
    pub(crate) javaSerializer: bool,
    pub(crate) filters: Vec<(Filter<'a>, bool)>,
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
        executor.exec(args.get("tmp-dir").map(Path::new))
            .map_err(RScriptExecutor::messageOnly)?;
        Ok(())
    }
}

impl<'a> GATKSparkTool<'a> {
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
        Ok((source.getReferencePath()?, dict))
    }

    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn getDefaultToolVCFHeaderLines(
        tool: &str,
        args: &ParsedArguments<'_>,
        declarations: &[(&str, Option<&str>)],
    ) -> HtsResult<Vec<ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine>> {
        use crate::{
            abstract_concordance_walker::getDateTimeForDisplay,
            queryname_sam::getCommandLineWithPlugins,
            variant_walker_base_native::internal,
        };
        use ruhtsjdk::htsjdk::variant::vcf::{
            VCFHeaderFields, VCFHeaderLine, VCFSimpleHeaderLine,
        };
        if args.get("add-output-vcf-command-line") == Some("false") {
            return Ok(Vec::new());
        }
        // Barclay renders the parsed Integer/Long values, not their original
        // spelling. In particular, the Long is printed before narrowing the
        // physical split size to int in the alignment reader.
        let mut explicit = tool.to_owned();
        let mut defaults = Vec::new();
        for &(name, default) in declarations {
            if !args.has(name) {
                defaults.push((name, default));
                continue;
            }
            for raw in args.values(name) {
                explicit.push_str(" --");
                explicit.push_str(name);
                explicit.push(' ');
                match name {
                    "bam-partition-size" => explicit.push_str(&bamPartitionSize(args)?.to_string()),
                    "min-align-length" | "min-mq" | "assembly-imprecise-evidence-overlap-uncertainty"
                    | "imprecise-variant-evidence-threshold" | "truth-interval-padding"
                    | "max-callable-imprecise-deletion-size" => {
                        use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
                        let value = parseInt(&JStr::from(raw.as_str())).map_err(internal)?;
                        explicit.push_str(&value.to_string());
                    }
                    _ => explicit.push_str(raw),
                }
            }
        }
        let command = getCommandLineWithPlugins(&explicit, args, &defaults, true, &[]);
        let mut fields = VCFHeaderFields::new();
        fields.insert("ID", tool);
        fields.insert("CommandLine", command.as_str());
        fields.insert("Version", "4.7.0.0");
        fields.insert("Date", getDateTimeForDisplay()?);
        Ok(vec![
            VCFHeaderLine::new("source", tool).map_err(internal)?.into(),
            VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
                .map_err(internal)?
                .into(),
        ])
    }

    pub(crate) fn initializeIntervals(
        args: &ParsedArguments,
        dict: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<(Option<Vec<SimpleInterval>>, bool)> {
        let all = args.values("intervals");
        // Barclay can retain the option name after null clears a list.
        if all.is_empty() && args.values("exclude-intervals").is_empty() {
            return Ok((None, false));
        }
        let dictionary = dict.ok_or_else(||user("We require at least one input source that has a sequence dictionary (reference or reads) when intervals are specified"))?;
        // As in IntervalArgumentCollection, retain unmapped through the
        // set operations and split it out only after exclusions.
        let specs = all.iter().map(String::as_str).collect::<Vec<_>>();
        let (regions, unmapped) = collectionWithFiles(&specs, args, dictionary)?
            .getReadTraversalParameters(dictionary)?;
        Ok((Some(regions), unmapped))
    }

    pub(crate) fn initializeInputs(
        context: &crate::spark_context_factory::LocalSparkContext,
        args: &'a ParsedArguments,
        defaults: &'static [&'static str],
    ) -> HtsResult<Self> {
        let splitSize = bamPartitionSplitSize(args)?;
        let filters = read_walker_native::sam::spark_filters(args, defaults)?;
        let workers = context.workers;
        let source = args
            .get("reference")
            .map(HtsPath::new)
            .transpose()
            .map_err(user)?;
        let (path, reference) = match source.as_ref() {
            Some(spec) => {
                let (path, dict) = Self::initializeReference(spec)?;
                (Some(path), Some(dict))
            }
            None => (None, None),
        };
        Self::initializeReads(
            args, filters, workers, context.javaSerializer, splitSize, path, reference.as_ref(),
        )
    }

    pub(crate) fn initializeReads(
        args: &'a ParsedArguments,
        filters: Vec<(Filter<'a>, bool)>,
        workers: usize,
        javaSerializer: bool,
        splitSize: i32,
        path: Option<&Path>,
        referenceDictionary: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        Self::initializeReadsWithFeatures(
            args, filters, workers, javaSerializer, splitSize, path, referenceDictionary, || Ok(()),
        )
    }

    /// GATKSparkTool.initializeToolInputs opens feature sources after the
    /// reads header and before parsing intervals or validating dictionaries.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn initializeReadsWithFeatures(
        args: &'a ParsedArguments,
        filters: Vec<(Filter<'a>, bool)>,
        workers: usize,
        javaSerializer: bool,
        splitSize: i32,
        path: Option<&Path>,
        referenceDictionary: Option<&SAMSequenceDictionary>,
        initializeFeatures: impl FnOnce() -> HtsResult<()>,
    ) -> HtsResult<Self> {
        if args.values("input").len() > 1 {
            return Err(user(
                "Sorry, we only support a single reads input for for this spark tool.",
            ));
        }
        let reads = args
            .get("input")
            .map(|input| ReadsSparkSource::new(input, args, path, workers, splitSize))
            .transpose()?;
        initializeFeatures()?;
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
            javaSerializer,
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

// Spark prints the tally before creating its optional output file. Even
// an unsuccessful file open must leave that line on standard output.
fn writeResult(result: &str, output: Option<&str>) -> HtsResult<()> {
    println!("{result}");
    if let Some(output) = output {
        createFile(output)?
            .write_all(result.as_bytes())
            .map_err(user)?;
    }
    Ok(())
}

fn instanceMain(tool: &str, argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = argv
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    if tool == "HaplotypeCallerSpark" {
        return crate::haplotype_caller_spark::HaplotypeCallerSpark::run(&raw);
    }
    #[cfg(all(feature = "gkl-bgzf", feature = "bwa-index", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
    if tool == "ReadsPipelineSpark" {
        // Unverified external BWA images cannot be passed to the mmap reader.
        // Embedded callers may supply an already resolved index to run().
        return crate::reads_pipeline_spark::ReadsPipelineSpark.run(&raw, None);
    }
    #[cfg(feature = "gkl-bgzf")]
    if matches!(tool, "CpxVariantReInterpreterSpark" | "SvDiscoverFromLocalAssemblyContigAlignmentsSpark") {
        return crate::sv_discover_from_local_assembly_contig_alignments_spark::instanceMain(tool, &raw);
    }
    let printVariants = tool == "PrintVariantsSpark";
    let variants = printVariants || tool == "CountVariantsSpark";
    let yieldMetrics = tool == "CollectQualityYieldMetricsSpark";
    let insertMetrics = tool == "CollectInsertSizeMetricsSpark";
    let multiple = tool == "CollectMultipleMetricsSpark";
    let pileup = tool == "PileupSpark";
    let compare = tool == "CompareDuplicatesSpark";
    let revert = tool == "RevertSamSpark";
    let mark = tool == "MarkDuplicatesSpark";
    let extract = tool == "ExtractOriginalAlignmentRecordsByNameSpark";
    let badKmers = tool == "FindBadGenomicKmersSpark";
    let metadata = tool == "CalcMetadataSpark";
    let svEvidence = tool == "ExtractSVEvidenceSpark";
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
    if svEvidence {
        specs.extend(crate::structural_variation_discovery_arguments::ARGUMENTS);
        specs.extend(crate::reads_spark_sink::ARGUMENTS);
    }
    // BaseRecalibratorSpark inherits the same Spark output arguments as
    // BQSRPipelineSpark, even though the first pass writes only a report.
    if writesReads || recalibrate {
        specs.extend(crate::reads_spark_sink::ARGUMENTS);
    }
    #[cfg(feature = "htsjdk-libdeflate")]
    if writesReads || printVariants {
        specs.push(crate::reads_spark_sink::USE_JDK_DEFLATER);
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
    if badKmers {
        specs.extend(crate::find_bad_genomic_kmers_spark::ARGUMENTS);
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
        if (recalibrate || badKmers) && spec.name == "reference" {
            spec.required = true;
        }
        if (svEvidence || metadata || pileup || printVariants || writesReads && !revert && !compare || recalibrate || badKmers)
            && spec.name == "output"
        {
            spec.required = true;
        }
        if (yieldMetrics || insertMetrics || multiple) && spec.name == "output" {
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
        if (variants || chartMetrics || multiple || badKmers) && spec.name == "input" {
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
    if !variants {
        specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    }
    let args = CommandLineArgumentParser::new(&specs)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    if recalibrate && !pipeline {
        crate::reads_spark_sink::validateArguments(&args)?;
    }
    let badKmerTool = badKmers.then(|| {
        crate::find_bad_genomic_kmers_spark::FindBadGenomicKmersSpark::parseArguments(&args)
    }).transpose()?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    if chartMetrics && args.has("chart") {
        crate::script_executor::ScriptExecutor::checkIfRunningInGatkLiteDocker(
            "Generating a chart file requires R, which is not available in the GATK Lite Docker image."
        ).map_err(crate::r_script_executor::RScriptExecutor::messageOnly)?;
    }
    let program = crate::spark_command_line_program::SparkCommandLineProgram::new(tool, &args);
    program.doWorkWithProperties(&args, |properties| {
        if writesReads || printVariants || pileup {
            crate::reads_spark_sink::takeUMask(properties)
        } else {
            Ok(None)
        }
    }, |context, mask| {
        let initialize = |defaults| GATKSparkTool::initializeInputs(context, &args, defaults);
        if let Some(tool) = badKmerTool {
            let ctx = initialize(&["WellformedReadFilter"])?;
            let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
            let source = ReferenceMultiSparkSource::new(&spec, GATKSparkTool::getReferenceWindowFunction())?;
            let readsDict = ctx.reads.as_ref().map(|r| r.getHeader().getSequenceDictionary());
            return tool.runTool(&source, readsDict)
                .map_err(crate::sv_file_utils::kmerFileMessageOnly);
        }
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
            return crate::variant_walker_spark::runPipeline(&args, context.maxTaskFailures, mask);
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
                let options = crate::mark_duplicates_spark::customCommandLineValidation(&args)?;
                let ctx = initialize(
                    crate::mark_duplicates_spark::getDefaultReadFilters(),
                )?;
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
            return crate::collect_multiple_metrics_spark::runTool(ctx, &args, selection);
        }
        if insertMetrics {
            let input = crate::collect_insert_size_metrics_spark::getInputArguments(&args)?;
            let defaults = crate::insert_size_metrics_collector::getDefaultReadFilters();
            let ctx = initialize(defaults)?;
            return crate::collect_insert_size_metrics_spark::runTool(ctx, &args, input);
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
        // These reductions request the reads immediately. Disq rejects
        // a bounded, unindexed BAM before any work or output is scheduled.
        if matches!(tool, "CountReadsSpark" | "CountBasesSpark" | "FlagStatSpark") {
            ctx.reads.as_ref().ok_or("Missing reads")?
                .checkIntervalIndex(&args, ctx.intervals.as_deref())?;
        }
        let result = match tool {
            "PileupSpark" => return crate::pileup_spark::processAlignments(ctx, &args, mask),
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
                return crate::collect_quality_yield_metrics_spark::runTool(ctx, &args)
            }
            "CountReadsSpark" => crate::count_reads_spark::runTool(ctx)?.to_string(),
            "CountBasesSpark" => crate::count_bases_spark::runTool(ctx)?.to_string(),
            "CountVariantsSpark" => crate::count_variants_spark::runTool(ctx, &args)?.to_string(),
            "FlagStatSpark" => crate::flag_stat_spark::runTool(ctx)?,
            _ => return Err(Failure(69, "Unsupported Spark tool.".into())),
        };
        writeResult(&result, args.get("output"))
    })
}

pub(crate) fn run_os(tool: &str, args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(tool, args))
}
