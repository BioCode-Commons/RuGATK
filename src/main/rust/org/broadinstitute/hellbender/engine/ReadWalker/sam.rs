//! Shared ReadWalker lifecycle for tools that create a presorted SAM/BAM writer.
use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
use super::{
    filter_options::native::validateWalkerPlugins, library, setReadTraversalBounds, Filter,
    Predicate, ReadsPathDataSource, ARGS,
};
use crate::{
    failure::{Failure, HtsResult},
    gatk_read_writer::GATKReadWriter,
    main_program::ToolUsage,
    required_interval_argument_collection::ReadIntervalOptions,
    queryname_sam::{createSAMWriter, exception, run_cli},
    sam_file_gatk_read_writer_native::SAMFileGATKReadWriter,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMFileHeader, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsString, process::ExitCode};

pub(crate) fn makeReadFilter<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
) -> HtsResult<Vec<Predicate<'a>>> {
    withMappingQualityDefault(args, defaults, 0)
}

pub(crate) fn withMappingQualityDefault<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
) -> HtsResult<Vec<Predicate<'a>>> {
    withReadLengthDefault(args, defaults, default_min, None)
}

pub(crate) fn withReadLengthDefault<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    default_length: Option<i32>,
) -> HtsResult<Vec<Predicate<'a>>> {
    resolveReadFiltersWithStringency(
        args, defaults, default_min, default_length,
        args.get("read-validation-stringency"), false,
    )?.predicates(args)
}

/// Separate descriptor validation from construction of predicates borrowing
/// parsed values. A writer can check required arguments in between the two.
pub(crate) struct ResolvedReadFilters {
    defaults: &'static [&'static str],
    min: i32,
    max: i32,
    default_length: Option<i32>,
}

pub(crate) fn resolveReadFiltersWithStringency(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    default_length: Option<i32>,
    stringency: Option<&str>,
    intervals_bound: bool,
) -> HtsResult<ResolvedReadFilters> {
    for (key, class, choices) in [
        (
            "read-validation-stringency",
            "ValidationStringency",
            "STRICT, LENIENT, SILENT",
        ),
        (
            "interval-set-rule",
            "IntervalSetRule",
            "UNION, INTERSECTION",
        ),
        (
            "interval-merging-rule",
            "IntervalMergingRule",
            "ALL, OVERLAPPING_ONLY",
        ),
    ] {
        let value = if key == "read-validation-stringency" {
            stringency
        } else if intervals_bound {
            continue;
        } else {
            args.get(key)
        };
        if let Some(raw) = value {
            if !choices.split(", ").any(|value| raw == value) {
                return Err(Failure(1, format!(
                    "Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for {class}. Allowed values are Possible values: {{{choices}}} "
                )));
            }
        }
    }
    let number = |key: &str, fallback: i32| -> HtsResult<i32> {
        args.get(key).map_or(Ok(fallback), |raw| {
            parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
            )))
        })
    };
    if !intervals_bound {
        number("interval-padding", 0)?;
        number("interval-exclusion-padding", 0)?;
    }
    for key in [
        "ambig-filter-bases",
        "mate-too-distant-length",
        "filter-too-short",
        "max-clipped-bases",
        "max-fragment-length",
        "min-fragment-length",
        "max-read-length",
        "min-read-length",
        "read-filter-max-hmer",
    ] {
        number(key, 0)?;
    }
    // CollectInsertSizeMetricsSpark registers MappingQualityReadFilter(0).
    // A filter enabled from the command line uses the no-arg constructor.
    let mapping_default = defaults.contains(&"MappingQualityReadFilter");
    let min = number(
        "minimum-mapping-quality",
        if mapping_default { default_min } else { 10 },
    )?;
    let max = number("maximum-mapping-quality", i32::MAX)?;
    library::validate_defaults(args, mapping_default, default_length.is_some())?;
    validateWalkerPlugins(args, defaults, true)?;
    Ok(ResolvedReadFilters { defaults, min, max, default_length })
}

impl ResolvedReadFilters {
    pub(crate) fn predicates<'a>(self, args: &'a ParsedArguments<'_>) -> HtsResult<Vec<Predicate<'a>>> {
        let Self { defaults, min, max, default_length } = self;
        let number = |key: &str, fallback: i32| -> HtsResult<i32> {
            args.get(key).map_or(Ok(fallback), |raw| crate::apply_bqsr_unique_arguments::integer(key, raw))
        };
        let mut filters = Vec::new();
        if !args.getDisableToolDefaultReadFilters() {
            for &name in defaults {
                if args.getUserDisabledReadFilterNames().iter().any(|n| n == name) {
                    continue;
                }
                let filter = match (name, default_length) {
                    ("ReadLengthReadFilter", Some(minimum)) => {
                        Filter::ReadLength(super::read_length_filter::ReadLengthReadFilter {
                            minimum: number("min-read-length", minimum)?,
                            maximum: number("max-read-length", i32::MAX)?,
                        })
                    }
                    _ => Filter::parse(name, args, min, max)?,
                };
                filters.push(Predicate::new(name, filter, false));
            }
        }
        for (names, inverted) in [
            (args.getUserEnabledReadFilterNames(), false),
            (args.getUserEnabledInvertedReadFilterNames(), true),
        ] {
            for name in names {
                if !inverted && filters.iter().any(|p| p.name == name) {
                    continue;
                }
                filters.push(Predicate::new(
                    name,
                    Filter::parse(name, args, min, max)?,
                    inverted,
                ));
            }
        }
        if filters.is_empty() {
            filters.push(Predicate::new(
                "AllowAllReadsReadFilter",
                Filter::AllowAll,
                false,
            ));
        }
        Ok(filters)
    }
}

pub(crate) fn spark_filters<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
) -> HtsResult<Vec<(Filter<'a>, bool)>> {
    Ok(makeReadFilter(args, defaults)?
        .into_iter()
        .map(|p| (p.filter, p.inverted))
        .collect())
}

pub(crate) trait SAMWriterReadWalker: Sized {
    const TOOL: &'static str;
    const DEFAULT_READ_FILTERS: &'static [&'static str] = &["WellformedReadFilter"];
    const PRESORTED: bool = true;
    const REQUIRES_REFERENCE: bool = false;
    const EXTRA_ARGS: &'static [Spec<'static>] = &[];
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self>;
    fn validate(_args: &ParsedArguments<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &ParsedArguments<'_>,
    ) -> HtsResult<SAMFileGATKReadWriter<'static>> {
        let header = header.tryClone().map_err(|e| exception(e.className(), e))?;
        createSAMWriter(Self::TOOL, Self::PRESORTED, header, args).map(SAMFileGATKReadWriter::new)
    }
    fn apply(
        &mut self,
        writer: &mut impl GATKReadWriter,
        read: SAMRecord,
    ) -> HtsResult<()>;
    fn writerFailed(&self) -> bool {
        false
    }

    fn closeTool(writer: &mut impl GATKReadWriter) -> HtsResult<()> {
        writer.close()
    }

    fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
        Self::validate(args)?;
        traverse_sam(
            args,
            Self::DEFAULT_READ_FILTERS,
            |header| Ok((Self::new(args)?, Self::onTraversalStart(header, args)?)),
            |(tool, writer), read| tool.apply(writer, read),
            |(tool, writer)| {
                // Abandon the pending block on addAlignment failure, as in the asynchronous
                // writer. Other traversal errors must still close and finalize the output.
                if tool.writerFailed() {
                    Ok(())
                } else {
                    Self::closeTool(writer)
                }
            },
        )
    }

    fn run_os(args: &[OsString]) -> ExitCode {
        if matches!(
            Self::TOOL,
            "PrintReads" | "UnmarkDuplicates" | "AddOriginalAlignmentTags"
                | "FixMisencodedBaseQualityReads" | "RevertBaseQualityScores"
        ) {
            let mut extra = Self::EXTRA_ARGS.to_vec();
            extra.push(Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false));
            return run_sam(args, Self::REQUIRES_REFERENCE, &extra, Self::execute);
        }
        run_sam(
            args,
            Self::REQUIRES_REFERENCE,
            Self::EXTRA_ARGS,
            Self::execute,
        )
    }
}

/// Both the single writer and SplitReads must validate and traverse records
/// in the same order, including closing output on a failed transformation.
pub(crate) fn traverse_sam<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
) -> HtsResult<()> {
    traverse_with_transform(args, defaults, start, |_| Ok(()), apply, close)
}

pub(crate) fn traverse_with_transform<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
) -> HtsResult<()> {
    traverse_with_mapping_quality(args, defaults, start, pre, apply, close, None)
}

/// For walkers which change their default MappingQualityReadFilter at traversal start.
pub(crate) fn traverse_with_mapping_quality<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
    minimum: Option<i32>,
) -> HtsResult<()> {
    traverse_partial(args, defaults, start, pre, apply, close, minimum, |_, _| false)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn traverse_partial<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
    minimum: Option<i32>,
    stop: impl Fn(&T, &SAMRecord) -> bool + Copy,
) -> HtsResult<()> {
    let mut filters = makeReadFilter(args, defaults)?;
    if let Some(value) = minimum {
        for predicate in &mut filters {
            if let Filter::MappingQuality(min, _) = &mut predicate.filter {
                *min = value;
            }
        }
    }
    let reference = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(super::input_error)?;
    let path = reference
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(super::input_error)?;
    let reference = path
        .map(crate::gatk_tool_native::initialize_reference)
        .transpose()?;
    let mut source = ReadsPathDataSource::new(args, path)?;
    let dict = source.getHeader().getSequenceDictionary();
    let (regions, unmapped) = setReadTraversalBounds(args, dict)?;
    if let Some(reference) = &reference {
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let reads = dict
                .getSequences()
                .iter()
                .map(|s| {
                    (
                        s.getSequenceName().unwrap_or_default().to_owned(),
                        s.getSequenceLength(),
                    )
                })
                .collect::<Vec<_>>();
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference",
                reference,
                "reads",
                &reads,
                source.has_cram,
            )?;
        }
    }
    source.setTraversalBounds(&regions, unmapped)?;
    if !unmapped && regions.len() <= 1 {
        source.prepare_sam_input(args);
    }
    ReadTraversal { source, regions, unmapped, filters }.traverse_partial(
        args, start, pre, apply, close, stop,
    )
}

/// GATKTool options not included in the smaller ReadWalker argument set.
/// Only walkers that bind the full set opt into these specs.
pub(crate) struct ReadToolOptions {
    intervals: ReadIntervalOptions,
    filters: ResolvedReadFilters,
    seconds: f64,
    retries: i32,
}

impl ReadToolOptions {
    pub(crate) const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("sequence-dictionary", "", false, false).taggable(),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        Spec::new("sites-only-vcf-output", "", true, false),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("seconds-between-progress-updates", "", false, false),
        Spec::new("lenient", "LE", true, false),
        Spec::new("gatk-config-file", "", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
    ];

    /// Bind common numeric arguments once. The startup checks for negative
    /// retries and the progress interval occur at different lifecycle stages.
    pub(crate) fn parse_numeric(args: &ParsedArguments<'_>) -> HtsResult<(i32, f64)> {
        use crate::flow_based_argument_collection_native::{doubleArg, integerArg, non_nullable};
        let number = |name: &str, alias: &str, default| {
            integerArg(args, name, default).map_err(|err| {
                if args.get(name) == Some("null") {
                    non_nullable(&format!("{alias}/{name}"))
                } else {
                    err
                }
            })
        };
        let seconds = doubleArg(args, "seconds-between-progress-updates", 10.0).map_err(|err| {
            if args.get("seconds-between-progress-updates") == Some("null") {
                non_nullable("seconds-between-progress-updates/seconds-between-progress-updates")
            } else {
                err
            }
        })?;
        // Match the option traversal order of GATK 4.7 command lines
        // when several numeric values fail conversion.
        number("cloud-index-prefetch-buffer", "CIPB", -1)?;
        let retries = number("gcs-max-retries", "gcs-retries", 20)?;
        number("cloud-prefetch-buffer", "CPB", 40)?;
        Ok((retries, seconds))
    }

    pub(crate) fn bind(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        use crate::flow_based_argument_collection_native::integerArg;
        let max = integerArg(args, "max-variants-per-shard", 0)?;
        if max < 0 {
            return Err(Failure(1, format!("Argument max-variants-per-shard has a bad value: {max}. minimum allowed value 0")));
        }
        let (retries, seconds) = Self::parse_numeric(args)?;
        let intervals = ReadIntervalOptions::bind(args)?;
        if args.has("input") && args.values("input").is_empty() {
            return Err(Failure(
                1,
                r#"Non "null" value must be provided for 'I/input'"#.into(),
            ));
        }
        let filters = resolveReadFiltersWithStringency(
            args,
            &["WellformedReadFilter"],
            0,
            None,
            args.get("read-validation-stringency")
                .filter(|v| *v != "null"),
            true,
        )?;
        Ok(Self {
            intervals,
            filters,
            seconds,
            retries,
        })
    }

    #[cold]
    pub(crate) fn binding_error(args: &ParsedArguments<'_>, usage: ToolUsage, err: &Failure) {
        if err.0 != 1 {
            return;
        }
        // Barclay reports mutex and missing-field errors after it has
        // discarded arguments belonging to inactive filter plugins.
        if err
            .1
            .contains(" cannot be used in conjunction with argument(s) ")
            || err.1.contains(" was missing: ")
        {
            usage.print_read_interval_error_usage(args, err);
        } else {
            usage.print_parse_error_usage();
        }
    }

    pub(crate) fn open<'a>(
        self,
        args: &'a ParsedArguments<'_>,
        usage: ToolUsage,
    ) -> HtsResult<ReadTraversal<'a>> {
        use crate::{
            gatk_tool_native::{initialize_reference, load_master_for_reads, InputHeaders},
            queryname_sam::scalarGATKPath,
        };
        use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};
        if self.retries < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "maxRetries must be >= 0",
            ));
        }
        let master = load_master_for_reads(args)?;
        let reference = scalarGATKPath(args, "reference")
            .map(HtsPath::new)
            .transpose()
            .map_err(|e| Failure(2, e.to_string()))?;
        let path = reference
            .as_ref()
            .map(IOPath::toPath)
            .transpose()
            .map_err(|e| Failure(2, e.to_string()))?;
        let ref_dict = path.map(initialize_reference).transpose()?;
        let mut source = ReadsPathDataSource::open(args, path, true)?;
        let reads = source.getHeader().getSequenceDictionary();
        let mut regions = Vec::new();
        let mut unmapped = false;
        if !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty() {
            // Parse against the master's coordinates, but always issue
            // queries by index in the actual (possibly merged) read header.
            let mut reference = SAMSequenceDictionary::new();
            let best = if let Some(master) = &master {
                master
            } else if let Some(dict) = &ref_dict {
                for (name, length) in dict {
                    reference
                        .addSequence(
                            SAMSequenceRecord::new(name, *length)
                                .map_err(|e| Failure(2, e.to_string()))?,
                        )
                        .map_err(|e| Failure(2, e.to_string()))?;
                }
                &reference
            } else {
                reads
            };
            let (intervals, useUnmapped) = self
                .intervals
                .resolve(args, best)
                .inspect_err(|e| usage.print_read_interval_error_usage(args, e))?;
            unmapped = useUnmapped;
            for range in intervals {
                regions.push(
                    QueryInterval::new(
                        reads.getSequenceIndex(range.getContig()),
                        range.getStart(),
                        range.getEnd(),
                    )
                    .map_err(|e| Failure(2, e))?,
                );
            }
            regions = QueryInterval::optimizeIntervals(&mut regions);
        }
        if (master.is_some() || ref_dict.is_some())
            && args.get("disable-sequence-dictionary-validation") != Some("true")
        {
            InputHeaders::validate_read_headers(master.as_ref(), ref_dict, reads, source.has_cram)?;
        }
        if !(self.seconds > 0.0) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "secondsBetweenUpdates must be > 0.0",
            ));
        }
        source.setTraversalBounds(&regions, unmapped)?;
        if !unmapped && regions.len() <= 1 {
            source.prepare_sam_input(args);
        }
        let filters = self
            .filters
            .predicates(args)
            .inspect_err(|err| Self::binding_error(args, usage, err))?;
        Ok(ReadTraversal {
            source,
            regions,
            unmapped,
            filters,
        })
    }
}

pub(crate) struct ReadTraversal<'a> {
    pub(crate) source: ReadsPathDataSource<'a>,
    pub(crate) regions: Vec<QueryInterval>,
    pub(crate) unmapped: bool,
    pub(crate) filters: Vec<Predicate<'a>>,
}

impl ReadTraversal<'_> {
    pub(crate) fn traverse_partial<T>(
        self,
        args: &ParsedArguments<'_>,
        start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
        pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
        apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
        close: impl FnOnce(&mut T) -> HtsResult<()>,
        stop: impl Fn(&T, &SAMRecord) -> bool + Copy,
    ) -> HtsResult<()> {
        let Self {
            mut source,
            regions,
            unmapped,
            mut filters,
        } = self;
        let mut state = start(source.getHeader())?;
        let result = super::filter_options::native::checkResolvedInstances(args).and_then(|()| {
            source.traverse_until(
                &regions,
                unmapped,
                &mut filters,
                &mut state,
                pre,
                apply,
                stop,
            )
        });
        let closed = close(&mut state);
        let total = result?;
        closed?;
        report_filter_counts(args, &filters, total);
        Ok(())
    }
}

pub(crate) fn report_filter_counts(args: &ParsedArguments<'_>, filters: &[Predicate<'_>], total: u64) {
    if matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG") {
        for p in filters {
            eprintln!(
                "{} read(s) filtered by: {}{} ",
                p.rejected,
                if p.inverted { "NOT " } else { "" },
                p.name
            );
        }
        if filters.len() > 1 {
            let rejected = filters.iter().map(|p| p.rejected).sum::<u64>();
            eprintln!("{rejected} total reads filtered out of {total} reads processed");
        }
    }
}

pub(crate) fn run_sam(
    args: &[OsString],
    requires_reference: bool,
    extra_args: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    run_cli(args, &sam_specs(requires_reference, extra_args), execute)
}

pub(crate) fn sam_specs(
    requires_reference: bool,
    extra_args: &[Spec<'static>],
) -> Vec<Spec<'static>> {
    let mut specs = ARGS.to_vec();
    for spec in &mut specs {
        match spec.name {
            "output" => spec.required = true,
            "reference" => spec.required = requires_reference,
            _ => {}
        }
    }
    specs.extend_from_slice(extra_args);
    specs.extend([
        Spec::new("create-output-bam-index", "OBI", true, false),
        Spec::new("create-output-bam-md5", "OBM", true, false),
        Spec::new("output-cram-version", "", false, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    ]);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    specs
}
