//! Shared ReadWalker lifecycle for tools that create a presorted SAM/BAM writer.
use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
use super::{
    filter_options::native::validateWalkerPlugins, library, Filter,
    Predicate, ReadsPathDataSource, ARGS,
};
use crate::{
    failure::{Failure, HtsResult},
    gatk_read_writer::GATKReadWriter,
    main_program::ToolUsage,
    optional_reference_input_argument_collection::OptionalReferenceInputArgumentCollection,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    required_interval_argument_collection::ReadIntervalOptions,
    queryname_sam::{createSAMWriter, exception, run_cli},
    sam_file_gatk_read_writer_native::SAMFileGATKReadWriter,
};
use ruhtsjdk::htsjdk::samtools::{QueryInterval, SAMFileHeader, SAMRecord};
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
    // The upper bound is a nullable Integer, the lower bound is a primitive int.
    let max = match args.get("maximum-mapping-quality") {
        Some("null") => i32::MAX,
        _ => number("maximum-mapping-quality", i32::MAX)?,
    };
    library::validate_defaults(args, mapping_default, default_length.is_some())?;
    validateWalkerPlugins(args, defaults, true)?;
    Ok(ResolvedReadFilters { defaults, min, max, default_length })
}

impl ResolvedReadFilters {
    /// The ordinary readers convert conditional operands alongside their
    /// file arguments. Check owners and resolve names before the tool's
    /// required arguments, leaving mutual exclusions to field validation.
    pub(super) fn from_bound(
        args: &ParsedArguments<'_>,
        defaults: &'static [&'static str],
        (min, max): (i32, i32),
    ) -> HtsResult<Self> {
        library::validate_owners(args, defaults.contains(&"MappingQualityReadFilter"), false)?;
        validateWalkerPlugins(args, defaults, true)?;
        Ok(Self { defaults, min, max, default_length: None })
    }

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
    sparkFiltersWithStringency(args, defaults, args.get("read-validation-stringency"))
}

pub(crate) fn sparkFiltersWithStringency<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
    stringency: Option<&str>,
) -> HtsResult<Vec<(Filter<'a>, bool)>> {
    Ok(resolveReadFiltersWithStringency(args, defaults, 0, None, stringency, false)?
        .predicates(args)?
        .into_iter()
        .map(|p| (p.filter, p.inverted))
        .collect())
}

fn experimental_writer(tool: &str) -> bool {
    matches!(tool, "AddOriginalAlignmentTags" | "ReadAnonymizer")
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
        Self::executeWithPaths(args, None, None, None)
    }

    fn executeWithPaths<'a>(
        args: &'a ParsedArguments<'_>,
        paths: Option<(super::TraversalPaths<'a>, ResolvedReadFilters)>,
        output: Option<&crate::gatk_path::GATKPath<'_>>,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<()> {
        Self::validate(args)?;
        let bound_reference = paths.as_ref().map(|(p, _)| p.reference);
        // An untagged "null" clears an optional reference. Keep the required
        // reference path intact for walkers that validate their own inputs.
        let reference = if bound_reference.is_some() {
            None
        } else if Self::REQUIRES_REFERENCE {
            args.get("reference")
        } else {
            crate::queryname_sam::scalarGATKPath(args, "reference")
        };
        traverse_partial(
            args,
            reference,
            paths,
            output,
            Self::DEFAULT_READ_FILTERS,
            experimental_writer(Self::TOOL).then_some(Self::TOOL),
            |header| {
                let tool = Self::new(args)?;
                let writer = if let Some(reference) = bound_reference {
                    let header = header.tryClone().map_err(|e| exception(e.className(), e))?;
                    let writer = crate::queryname_sam::createSAMWriterWithPaths(
                        Self::TOOL, Self::PRESORTED, header, args, output, reference.getReferencePath()?,
                        temp,
                    )?;
                    SAMFileGATKReadWriter::new(writer)
                } else {
                    Self::onTraversalStart(header, args)?
                };
                Ok((tool, writer))
            },
            |_| Ok(()),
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
            None,
            |_, _| false,
        )
    }

    fn validate_incomplete(args: &ParsedArguments<'_>) -> HtsResult<()> {
        Self::validate(args)?;
        validateWalkerPlugins(args, Self::DEFAULT_READ_FILTERS, true)
    }

    fn run_os(args: &[OsString]) -> ExitCode {
        if matches!(
            Self::TOOL,
            "PrintReads" | "UnmarkDuplicates" | "AddOriginalAlignmentTags"
                | "FixMisencodedBaseQualityReads" | "RevertBaseQualityScores"
        ) {
            let mut extra = Self::EXTRA_ARGS.to_vec();
            extra.push(Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false));
            if Self::TOOL == "PrintReads" {
                extra.push(super::SEQUENCE_DICTIONARY);
                ReadToolOptions::extend_inherited(&mut extra);
                // An argument file can request help before opening any paths.
                extra.push(Spec::new("help", "h", true, true));
            }
            let mut specs = sam_specs(Self::REQUIRES_REFERENCE, &extra);
            for spec in &mut specs {
                if Self::TOOL == "PrintReads" {
                    ReadToolOptions::preserve_flag_alias(spec);
                }
                if crate::queryname_sam::isPrintReadsTaggedPath(Self::TOOL, spec.name) {
                    spec.taggable = true;
                    // Defer required-field checks until earlier paths in a
                    // cleared input collection have been constructed.
                    if matches!(spec.name, "input" | "output") {
                        spec.required = false;
                    }
                }
            }
            if Self::TOOL == "PrintReads" {
                use crate::queryname_sam::{withCheckedTempPath, withParsedArguments};
                // Keep the bound arguments alive through startup so a reader
                // can borrow the original index paths without a second parse.
                return crate::variant_walker::native::report(withParsedArguments(
                    args, &specs, Some(crate::main_program::ToolUsage::PrintReads), |parsed| {
                        let usage = crate::main_program::ToolUsage::PrintReads;
                        let arguments = super::bindReadPaths(parsed, || {
                            crate::gatk_path::GATKPath::fromArguments(parsed, "output")
                        }).inspect_err(|_| usage.print_parse_error_usage())?;
                        let filters = ResolvedReadFilters::from_bound(
                            parsed, Self::DEFAULT_READ_FILTERS, arguments.mapping,
                        ).inspect_err(|e| ReadToolOptions::binding_error(parsed, usage, e))?;
                        // Required fields are checked in declaration order,
                        // after conversion of every supplied argument.
                        if !parsed.has("output") || arguments.reads.sources.is_empty() {
                            let key = if parsed.has("output") { "input" } else { "output" };
                            let error = Failure(1, format!("Argument {key} was missing: Argument '{key}' is required"));
                            ReadToolOptions::binding_error(parsed, usage, &error);
                            return Err(error);
                        }
                        // Check required plugin options after the tool's own
                        // operands, while usage can still show the active groups.
                        library::check_header_arguments(parsed)
                            .inspect_err(|e| ReadToolOptions::binding_error(parsed, usage, e))?;
                        arguments.start(Self::TOOL, |bound, temp| {
                            let output = bound.output;
                            let paths = super::TraversalPaths {
                                reads: bound.reads, reference: &bound.reference, master: bound.master,
                                seconds: bound.seconds, intervals: bound.intervals,
                            };
                            withCheckedTempPath(parsed, crate::gkl_bgzf::Level::Writer, temp, |checked| {
                                Self::executeWithPaths(parsed, Some((paths, filters)), output.as_ref(), checked)
                            })
                        })
                    },
                ));
            }
            return run_writer_cli(
                Self::TOOL, args, specs, Self::DEFAULT_READ_FILTERS, Self::validate_incomplete, Self::execute,
            );
        }
        if Self::TOOL == "ReadAnonymizer" {
            return run_writer_cli(
                Self::TOOL, args, sam_specs(Self::REQUIRES_REFERENCE, Self::EXTRA_ARGS),
                Self::DEFAULT_READ_FILTERS, Self::validate_incomplete, Self::execute,
            );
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
    traverse_partial(
        args, args.get("reference"), None, None, defaults, None, start, pre, apply, close, minimum, |_, _| false,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn traverse_partial<'a, T>(
    args: &'a ParsedArguments<'_>,
    reference: Option<&str>,
    paths: Option<(super::TraversalPaths<'a>, ResolvedReadFilters)>,
    output: Option<&crate::gatk_path::GATKPath<'_>>,
    defaults: &'static [&'static str],
    experimental: Option<&str>,
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
    minimum: Option<i32>,
    stop: impl Fn(&T, &SAMRecord) -> bool + Copy,
) -> HtsResult<()> {
    // A bound command already converted its operands and checked the plugins.
    let (paths, mut filters) = match paths {
        Some((paths, resolved)) => (Some(paths), resolved.predicates(args)?),
        None => (None, makeReadFilter(args, defaults)?),
    };
    // The status banner follows plugin checks but precedes opening the inputs.
    if let Some(tool) = experimental.filter(|_| crate::logging_utils::warnEnabled()) {
        crate::tool_status::warnOnToolStatus(tool, crate::tool_status::ToolStatus::Experimental);
    }
    if let Some(value) = minimum {
        for predicate in &mut filters {
            if let Filter::MappingQuality(min, _) = &mut predicate.filter {
                *min = value;
            }
        }
    }
    let bound = paths.is_some();
    let seconds = paths.as_ref().map(|p| p.seconds)
        .filter(|_| crate::command_line_program_native::infoEnabled());
    let (mut source, regions, unmapped) = super::openReadTraversal(args, reference, paths)?;
    if !unmapped && regions.len() <= 1 {
        if let Some(output) = output {
            source.prepare_sam_input_at(output.asHtsPath());
        } else if !bound {
            source.prepare_sam_input(args);
        }
    }
    if let Some(seconds) = seconds {
        // PrintReads opens its writer before the meter starts. Close it on
        // all paths, keeping the traversal error if close also fails.
        let mut state = start(source.getHeader())?;
        let result = (|| {
            let mut progress = super::ReadProgress::start(seconds)?;
            super::filter_options::native::checkResolvedInstances(args)?;
            let total = source.traverse_until(
                &regions, unmapped, &mut filters, &mut (&mut state, &mut progress), pre,
                |(state, meter), read| meter.apply(read, |read| apply(state, read)),
                |(state, _), read| stop(state, read),
            )?;
            report_filter_counts(args, &filters, total);
            progress.stop()
        })();
        return result.and(close(&mut state));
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

    // Barclay keeps equal short and long names in diagnostics. Set the
    // aliases only on these commands' local copies of the shared specs.
    pub(crate) fn preserve_flag_alias(spec: &mut Spec<'_>) {
        use crate::standard_argument_definitions as names;
        if matches!(spec.name,
            names::DISABLE_SEQUENCE_DICT_VALIDATION_NAME | names::ADD_OUTPUT_SAM_PROGRAM_RECORD
                | names::ADD_OUTPUT_VCF_COMMANDLINE
        ) {
            spec.short = spec.name;
        }
    }

    // Text outputs and PrintReads inherit all the GATKTool controls for
    // variant writers. Only the shard limit has a range check when no
    // variant writer is created. Configuration and the master dictionary
    // are supplied separately by the command entry points.
    pub(crate) fn extend_inherited(specs: &mut Vec<Spec<'static>>) {
        specs.extend(Self::ARGUMENTS.iter().copied().filter_map(|mut spec| {
            match spec.name {
                "sequence-dictionary" | "gatk-config-file" => return None,
                // Barclay retains both equal aliases in option diagnostics.
                "seconds-between-progress-updates" => spec.short = spec.name,
                _ => {}
            }
            Some(spec)
        }));
    }

    /// Preserve inherited short names on local assembly callers.
    pub(crate) fn assembly_writer_options(fields: &mut Vec<Spec<'static>>) {
        for spec in Self::ARGUMENTS.iter().filter(|s| matches!(s.name,
            "create-output-variant-index" | "create-output-variant-md5" | "lenient"))
            .chain(Self::WRITER_ARGUMENTS.iter()).chain(ARGS.iter().filter(|s|
                s.name == "add-output-sam-program-record")) {
            if let Some(old) = fields.iter_mut().find(|s| s.name == spec.name) {
                old.short = spec.short;
            } else {
                fields.push(*spec);
            }
        }
    }

    pub(crate) const WRITER_ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("create-output-bam-index", "OBI", true, false),
        Spec::new("create-output-bam-md5", "OBM", true, false),
        Spec::new("output-cram-version", "", false, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    ];

    /// Bind common numeric arguments once. The startup checks for negative
    /// retries and the progress interval occur at different lifecycle stages.
    pub(crate) fn parse_numeric(args: &ParsedArguments<'_>) -> HtsResult<(i32, f64)> {
        let seconds = Self::parse_seconds(args)?;
        let retries = Self::parse_cloud(args)?;
        Ok((retries, seconds))
    }

    pub(crate) fn parse_seconds(args: &ParsedArguments<'_>) -> HtsResult<f64> {
        use crate::flow_based_argument_collection_native::{doubleArg, non_nullable};
        doubleArg(args, "seconds-between-progress-updates", 10.0).map_err(|err| {
            if args.get("seconds-between-progress-updates") == Some("null") {
                non_nullable("seconds-between-progress-updates/seconds-between-progress-updates")
            } else {
                err
            }
        })
    }

    fn cloud_number(
        args: &ParsedArguments<'_>, name: &str, alias: &str, default: i32,
    ) -> HtsResult<i32> {
        use crate::flow_based_argument_collection_native::{integerArg, non_nullable};
        integerArg(args, name, default).map_err(|err| {
            if args.get(name) == Some("null") {
                non_nullable(&format!("{alias}/{name}"))
            } else {
                err
            }
        })
    }

    pub(crate) fn parse_index_prefetch(args: &ParsedArguments<'_>) -> HtsResult<i32> {
        Self::cloud_number(args, "cloud-index-prefetch-buffer", "CIPB", -1)
    }

    pub(crate) fn parse_retries(args: &ParsedArguments<'_>) -> HtsResult<i32> {
        Self::cloud_number(args, "gcs-max-retries", "gcs-retries", 20)
    }

    pub(crate) fn parse_prefetch(args: &ParsedArguments<'_>) -> HtsResult<i32> {
        Self::cloud_number(args, "cloud-prefetch-buffer", "CPB", 40)
    }

    pub(crate) fn parse_cloud(args: &ParsedArguments<'_>) -> HtsResult<i32> {
        // Match the option traversal order of GATK 4.7 command lines
        // when several numeric values fail conversion.
        Self::parse_index_prefetch(args)?;
        let retries = Self::parse_retries(args)?;
        Self::parse_prefetch(args)?;
        Ok(retries)
    }

    pub(crate) fn validate_shard_limit(args: &ParsedArguments<'_>) -> HtsResult<()> {
        use crate::flow_based_argument_collection_native::integerArg;
        let max = integerArg(args, "max-variants-per-shard", 0)?;
        if max < 0 {
            return Err(Failure(1, format!("Argument max-variants-per-shard has a bad value: {max}. minimum allowed value 0")));
        }
        Ok(())
    }

    pub(crate) fn bind(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        Self::bind_with_defaults(args, &["WellformedReadFilter"])
    }

    pub(crate) fn bind_with_defaults(
        args: &ParsedArguments<'_>, defaults: &'static [&'static str],
    ) -> HtsResult<Self> {
        Self::validate_shard_limit(args)?;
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
            defaults,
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
        self.open_with_intervals(args, usage, |intervals, _| Ok(intervals))
    }

    // Pair walkers keep the requested ranges for membership checks but query
    // the input over padded, merged ranges using this same dictionary.
    pub(crate) fn open_with_intervals<'a>(
        self,
        args: &'a ParsedArguments<'_>,
        usage: ToolUsage,
        transform: impl FnOnce(
            Vec<crate::simple_interval::SimpleInterval>,
            &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
        ) -> HtsResult<Vec<crate::simple_interval::SimpleInterval>>,
    ) -> HtsResult<ReadTraversal<'a>> {
        use crate::gatk_tool_native::{initialize_reference, load_master_for_reads, InputHeaders};
        use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};
        if self.retries < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "maxRetries must be >= 0",
            ));
        }
        let master = load_master_for_reads(args)?;
        let reference = OptionalReferenceInputArgumentCollection::new(
            crate::queryname_sam::scalarGATKPath(args, "reference"),
        )?;
        let path = reference.getReferencePath()?;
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
            let intervals = transform(intervals, best)?;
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
        crate::progress_meter::ProgressMeter::validateSeconds(self.seconds)?;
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
        Predicate::report(filters, total);
    }
}

/// Barclay converts supplied values and resolves filter names before it checks
/// required operands. Only the latter errors show the selected filter groups.
pub(crate) fn run_writer_cli(
    tool: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
    mut specs: Vec<Spec<'static>>,
    defaults: &[&str],
    validate: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    let usage = ToolUsage::from_pages(tool);
    let mut required = [false; 3];
    let keys = ["output", "input", "reference"];
    for spec in &mut specs {
        if let Some(i) = keys.iter().position(|name| *name == spec.name) {
            required[i] = spec.required;
            spec.required = false;
        }
    }
    crate::variant_walker::native::report(crate::queryname_sam::withParsedArguments(
        args, &specs, usage, |parsed| {
            let experimental = experimental_writer(tool);
            let verbosity = if experimental {
                crate::logging_utils::bindVerbosity(parsed.get("verbosity"))
                    .inspect_err(|_| {
                        if let Some(page) = usage {
                            page.print_parse_error_usage();
                        }
                    })?
            } else {
                None
            };
            for (key, needed) in keys.into_iter().zip(required) {
                if needed && !parsed.has(key) {
                    validate(parsed).inspect_err(|e| {
                        if let Some(page) = usage {
                            ReadToolOptions::binding_error(parsed, page, e);
                        }
                    })?;
                    if let Some(page) = usage {
                        // The descriptor checks the declared defaults here, before
                        // it removes disabled filters from the traversal set.
                        page.print_filter_usage(parsed, |name| defaults.contains(&name));
                    }
                    return Err(Failure(1, format!(
                        "Argument {key} was missing: Argument '{key}' is required"
                    )));
                }
            }
            // A cleared level binds successfully. Reject invalid plugins before
            // applying that level, and never start a writer after a null clear.
            if experimental && verbosity.is_none() {
                validate(parsed).inspect_err(|e| {
                    if let Some(page) = usage {
                        ReadToolOptions::binding_error(parsed, page, e);
                    }
                })?;
            }
            let start = || crate::queryname_sam::withCommandLineStartup(
                parsed, crate::gkl_bgzf::Level::Writer, usage,
                |_| execute(parsed).inspect_err(|e| {
                    if let Some(page) = usage {
                        ReadToolOptions::binding_error(parsed, page, e);
                    }
                }),
            );
            if experimental {
                crate::logging_utils::withBoundVerbosity(verbosity, start)
            } else {
                start()
            }
        },
    ))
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
    specs.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    specs
}
