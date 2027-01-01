//! ReferenceWalker.java, local reference-only traversal with the default window.
#![allow(non_snake_case)]

use crate::{
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    gatk_tool_native::{sequences, InputHeaders},
    genome_loc_sorted_set_native::createSetFromSequenceDictionary,
    interval_argument_collection_native::IntervalArgumentCollection,
    main_program::ToolUsage,
    optional_interval_argument_collection::OptionalIntervalArgumentCollection,
    progress_meter::ProgressMeter,
    read_input_argument_collection::{READ_INDEX, READ_VALIDATION_STRINGENCY},
    read_walker_native::{
        filter_options::native::{checkResolvedInstances, validateWalkerPlugins},
        bindOptionalReadPaths, library, sam::ReadToolOptions, ReadArguments, ReadsPathDataSource,
    },
    reference_context_native::ReferenceContext,
    reference_utils_native::loadFastaDictionaryPath,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    standard_argument_definitions as names,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments};

pub(crate) trait ReferenceWalker {
    fn initializeFeatures(
        &mut self,
        _reference: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<()> {
        Ok(())
    }
    fn onTraversalStart(&mut self) -> HtsResult<()> {
        Ok(())
    }
    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()>;
    fn onTraversalSuccess(&mut self) -> HtsResult<()>;
    fn closeTool(&mut self) -> HtsResult<()> {
        Ok(())
    }
}

pub(crate) fn traverse(
    path: &str,
    intervals: &IntervalArgumentCollection<'_>,
    walker: &mut impl ReferenceWalker,
) -> HtsResult<()> {
    traverseWithIntervals(path, walker, |dictionary| intervals.getTraversalParameters(dictionary))
}

pub(crate) fn traverseWithIntervals(
    path: &str,
    walker: &mut impl ReferenceWalker,
    resolve: impl FnOnce(&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary)
        -> HtsResult<Vec<crate::simple_interval::SimpleInterval>>,
) -> HtsResult<()> {
    let path = HtsPath::new(path).map_err(crate::variant_walker::native::user)?;
    traversePathWithIntervals(path.toPath().map_err(crate::variant_walker::native::user)?, walker, resolve)
}

/// Accept a path already bound by the command parser without rebuilding its URI.
pub(crate) fn traversePathWithIntervals(
    path: &std::path::Path,
    walker: &mut impl ReferenceWalker,
    resolve: impl FnOnce(&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary)
        -> HtsResult<Vec<crate::simple_interval::SimpleInterval>>,
) -> HtsResult<()> {
    let mut reference = ReferenceContext::new(path)?;
    let result = (|| {
        let dictionary = reference.getSequenceDictionary()?;
        walker.initializeFeatures(dictionary)?;
        let ranges = resolve(dictionary)?;
        walker.onTraversalStart()?;
        for interval in ranges {
            let mut locus = i64::from(interval.getStart());
            let stop = i64::from(interval.getEnd());
            while locus <= stop {
                let bases = reference.sequentialBases(interval.getContig(), locus, stop)?;
                walker.apply(interval.getContig(), locus as i32, bases)?;
                locus += bases.len() as i64;
            }
        }
        walker.onTraversalSuccess()
    })();
    let close = walker.closeTool();
    close.and(result).and(reference.close())
}

const OPTIONS: &[Spec<'static>] = &[
    Spec::new(names::TMP_DIR_NAME, "", false, false).taggable(),
    Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
    Spec::new("disable-sequence-dictionary-validation", "disable-sequence-dictionary-validation", true, false),
    Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
    Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
    Spec::new("cloud-prefetch-buffer", "CPB", false, false),
    Spec::new("gcs-max-retries", "gcs-retries", false, false),
    Spec::new("gcs-project-for-requester-pays", "", false, false),
    // These GATKTool options are converted by Barclay for every traversal.
    // SAM and VCF writer settings do not change reference text outputs.
    Spec::new(names::LENIENT_LONG_NAME, names::LENIENT_SHORT_NAME, true, false),
    Spec::new(names::ADD_OUTPUT_SAM_PROGRAM_RECORD, names::ADD_OUTPUT_SAM_PROGRAM_RECORD, true, false),
    Spec::new(names::ADD_OUTPUT_VCF_COMMANDLINE, names::ADD_OUTPUT_VCF_COMMANDLINE, true, false),
    Spec::new(names::CREATE_OUTPUT_VARIANT_INDEX_LONG_NAME, names::CREATE_OUTPUT_VARIANT_INDEX_SHORT_NAME, true, false),
    Spec::new(names::CREATE_OUTPUT_VARIANT_MD5_LONG_NAME, names::CREATE_OUTPUT_VARIANT_MD5_SHORT_NAME, true, false),
    Spec::new(names::SITES_ONLY_LONG_NAME, "", true, false),
    Spec::new(names::MAX_VARIANTS_PER_SHARD_LONG_NAME, "", false, false),
    Spec::new(names::DISABLE_BAM_INDEX_CACHING_LONG_NAME, names::DISABLE_BAM_INDEX_CACHING_SHORT_NAME, true, false),
    Spec::new(names::INPUT_LONG_NAME, names::INPUT_SHORT_NAME, false, true).taggable(),
    READ_INDEX.taggable(),
    READ_VALIDATION_STRINGENCY,
    crate::optional_reference_input_argument_collection::REFERENCE.taggable(),
    OptionalIntervalArgumentCollection::INTERVALS,
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
];

pub(crate) fn referenceArguments(
    command: &[Spec<'static>],
) -> Vec<Spec<'static>> {
    let mut options = vec![Spec::new("help", "h", true, true)];
    options.extend_from_slice(command);
    options.extend_from_slice(OPTIONS);
    options.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
    options.extend(crate::read_walker_native::ARGS.iter().filter(|s| matches!(
        s.name, "read-filter" | "inverted-read-filter" | "disable-read-filter" |
            "disable-tool-default-read-filters" | "minimum-mapping-quality" | "maximum-mapping-quality"
    )).copied());
    options.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    options
}

/// Bind the common ReferenceWalker inputs before opening files or displaying
/// the usage for a missing required argument.
pub(crate) fn bindReference<'a, T>(
    parsed: &'a ParsedArguments<'a>,
    usage: ToolUsage,
    requireOutput: bool,
    bindOutput: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<ReadArguments<'a, T, Option<GATKPath<'a>>>> {
    for warning in &parsed.warnings {
        eprintln!("WARN  NamedArgumentDefinition - {warning}");
    }
    let arguments = bindOptionalReadPaths(parsed, bindOutput)
        .inspect_err(|_| usage.print_parse_error_usage())?;
    let filters = library::has_header_arguments(parsed);
    if filters {
        library::validate_bound_header_arguments(parsed)
            .and_then(|_| validateWalkerPlugins(parsed, &["WellformedReadFilter"], true))
            .inspect_err(|_| usage.print_parse_error_usage())?;
    }
    let missing = |name: &str| {
        let error = Failure(1, format!("Argument {name} was missing: Argument '{name}' is required"));
        usage.print_read_interval_error_usage(parsed, &error);
        error
    };
    if requireOutput && !parsed.has("output") {
        return Err(missing("output"));
    }
    if !parsed.has("reference") {
        return Err(missing("reference"));
    }
    if filters {
        library::check_header_arguments(parsed)
            .inspect_err(|error| usage.print_read_interval_error_usage(parsed, error))?;
    }
    Ok(arguments)
}

/// Commands consume bases only. Optional reads still participate in header,
/// interval and plugin checks. Do not advance a read cursor for these walkers.
struct BoundWalker<'a, W> {
    command: W,
    progressMeter: Option<ProgressMeter<'static>>,
    readFilterArguments: Option<&'a ParsedArguments<'a>>,
}

impl<W: ReferenceWalker> ReferenceWalker for BoundWalker<'_, W> {
    fn initializeFeatures(&mut self, dictionary: &SAMSequenceDictionary) -> HtsResult<()> {
        self.command.initializeFeatures(dictionary)
    }

    fn onTraversalStart(&mut self) -> HtsResult<()> {
        self.command.onTraversalStart()?;
        if let Some(meter) = &mut self.progressMeter {
            meter.start()?;
        }
        // ReferenceWalker.makeReadFilter runs after the output is open.
        // Only a walker with reads assigns a header to the resolved filters.
        if let Some(args) = self.readFilterArguments {
            checkResolvedInstances(args)?;
            library::initialize_header_arguments(args)?;
        }
        Ok(())
    }

    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()> {
        self.command.apply(contig, start, bases)?;
        if let Some(meter) = &mut self.progressMeter {
            // ReferenceWalker updates once per base. Keep those same clock
            // checkpoints without a second pass over the sequence bytes.
            let step = ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS;
            let mut next = i64::from(start);
            let stop = next + bases.len() as i64;
            while next < stop {
                let count = (step - meter.numRecordsProcessed() % step).min(stop - next);
                next += count;
                meter.update_by(|| Ok(Some((contig.to_owned(), (next - 1) as i32))), count)?;
            }
        }
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        if let Some(meter) = &mut self.progressMeter {
            meter.stop()?;
        }
        self.command.onTraversalSuccess()
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        self.command.closeTool()
    }
}

/// Initialize a reference traversal in GATKTool startup order. The output
/// callback is deferred until interval and dictionary validation have passed.
pub(crate) fn traverseBound<'a, T, W: ReferenceWalker>(
    parsed: &'a ParsedArguments<'a>,
    usage: ToolUsage,
    bound: ReadArguments<'a, T, Option<GATKPath<'a>>>,
    makeCommand: impl FnOnce(T) -> W,
    checkOutput: impl FnOnce() -> HtsResult<()>,
) -> HtsResult<()> {
    let ReadArguments { reads: readPaths, reference, master, intervals, output, seconds, .. } = bound;
    let limited = !parsed.values("intervals").is_empty() || !parsed.values("exclude-intervals").is_empty();
    let progressMeter = if infoEnabled() && seconds > 0.0 {
        let mut meter = ProgressMeter::new(seconds)?;
        meter.setRecordLabel("bases")?;
        Some(meter)
    } else {
        None
    };
    let mut tool = BoundWalker {
        command: makeCommand(output),
        progressMeter,
        readFilterArguments: (!readPaths.sources.is_empty() && library::has_header_arguments(parsed))
            .then_some(parsed),
    };
    // GATKTool loads the master before the reference, even when
    // cross-validation was disabled. Only explicit intervals use it.
    let master = master.as_ref().map(loadFastaDictionaryPath).transpose()?;
    let path = reference.as_ref().map(GATKPath::toPath).transpose()?;
    let mut reads = None;
    let prepare = |reference: Option<&SAMSequenceDictionary>| -> HtsResult<Option<Vec<SimpleInterval>>> {
        // GATKTool initializes optional reads after the reference.
        // This walker only consumes their header, never a read cursor.
        if !readPaths.sources.is_empty() {
            reads = Some(ReadsPathDataSource::openBound(parsed, path, true, readPaths)?);
        }
        let reads = reads.as_ref();
        let readDictionary = reads.map(|s| s.getHeader().getSequenceDictionary());
        let ranges = if limited {
            let dictionary = master.as_ref().or(reference).or(readDictionary).ok_or_else(|| user(concat!(
                "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
            )))?;
            Some(intervals.resolve(parsed, dictionary)
                .map(|(ranges, _)| ranges)
                .inspect_err(|error| usage.print_read_interval_error_usage(parsed, error))?)
        } else {
            None
        };
        if parsed.get("disable-sequence-dictionary-validation") != Some("true") {
            if let (Some(source), Some(dict)) = (reads, readDictionary) {
                InputHeaders::validate_read_headers(
                    master.as_ref(), reference.map(sequences).transpose()?, dict, source.has_cram,
                )?;
            } else if let (Some(master), Some(reference)) = (&master, reference) {
                validateDictionaries(
                    "master sequence dictionary", &sequences(master)?,
                    "reference", &sequences(reference)?, false,
                )?;
            }
        }
        ProgressMeter::validateSeconds(seconds)?;
        checkOutput()?;
        Ok(ranges)
    };
    let result = if let Some(path) = path {
        traversePathWithIntervals(path, &mut tool, |dictionary| {
            match prepare(Some(dictionary))? {
                Some(ranges) => Ok(ranges),
                None => createSetFromSequenceDictionary(dictionary),
            }
        })
    } else {
        // An explicit untagged null satisfies Barclay's -R presence
        // check. Even with a dictionary there is no reference source.
        prepare(None).and_then(|ranges| {
            let result = tool.onTraversalStart().and_then(|_| match ranges {
                None => Err(Failure(3, concat!(
                    "java.lang.NullPointerException: Cannot invoke \"java.util.List.iterator()\" because the return value of ",
                    "\"org.broadinstitute.hellbender.engine.ReferenceWalker.getTraversalIntervals()\" is null"
                ).into())),
                Some(ranges) if ranges.is_empty() => tool.onTraversalSuccess(),
                Some(_) => Err(Failure(3, concat!(
                    "java.lang.NullPointerException: Cannot invoke ",
                    "\"org.broadinstitute.hellbender.engine.ReferenceDataSource.getSequenceDictionary()\" ",
                    "because \"this.dataSource\" is null"
                ).into())),
            });
            // doWork's try-with-resources preserves the first failure.
            result.and(tool.closeTool())
        })
    };
    result.and(reads.as_mut().map_or(Ok(()), ReadsPathDataSource::close))
}
