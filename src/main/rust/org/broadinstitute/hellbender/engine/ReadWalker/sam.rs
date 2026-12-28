//! Shared ReadWalker lifecycle for tools that create a presorted SAM/BAM writer.
use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
use super::{
    filter_options::native::validateAndResolvePlugins, library, setReadTraversalBounds, Filter,
    Predicate, ReadsPathDataSource, ARGS,
};
use crate::{
    failure::{Failure, HtsResult},
    gatk_read_writer::GATKReadWriter,
    queryname_sam::{createSAMWriter, exception, run_cli},
    sam_file_gatk_read_writer_native::SAMFileGATKReadWriter,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMRecord},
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
    withResolvedReadFilters(args, defaults, default_min, default_length, || Ok(()))
        .map(|(filters, ())| filters)
}

/// Barclay resolves the read filter descriptor before validating the tool's
/// fields. A caller with another descriptor can resolve it and check its own
/// required fields before validation of the filter-specific fields.
pub(crate) fn withResolvedReadFilters<'a, T>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    default_length: Option<i32>,
    after_descriptor: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<(Vec<Predicate<'a>>, T)> {
    let (resolved, bound) = resolveReadFilters(
        args, defaults, default_min, default_length, after_descriptor,
    )?;
    Ok((resolved.predicates(args)?, bound))
}

/// Plugin selection and scalar binding happen once per invocation. Each
/// Spark partition still owns its predicate state, header and rejection counts.
pub(crate) struct ResolvedReadFilters {
    defaults: &'static [&'static str],
    min: i32,
    max: i32,
    default_length: Option<i32>,
    values: library::BoundValues,
}

pub(crate) fn resolveReadFilters<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    default_length: Option<i32>,
    after_descriptor: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<(ResolvedReadFilters, T)> {
    resolveReadFiltersWithStringency(
        args, defaults, default_min, default_length, args.get("read-validation-stringency"),
        after_descriptor,
    )
}

/// The parser may leave a nullable ValidationStringency unset. Such a
/// value reaches the header codec after all plugin and path checks.
pub(crate) fn resolveReadFiltersWithStringency<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    default_length: Option<i32>,
    stringency: Option<&str>,
    after_descriptor: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<(ResolvedReadFilters, T)> {
    let mut values = library::bind_values(args)?;
    for (key, raw, class, choices) in [
        (
            "read-validation-stringency",
            stringency,
            "ValidationStringency",
            "STRICT, LENIENT, SILENT",
        ),
        (
            "interval-set-rule",
            args.get("interval-set-rule"),
            "IntervalSetRule",
            "UNION, INTERSECTION",
        ),
        (
            "interval-merging-rule",
            args.get("interval-merging-rule"),
            "IntervalMergingRule",
            "ALL, OVERLAPPING_ONLY",
        ),
    ] {
        if let Some(raw) = raw {
            if !choices.split(", ").any(|value| raw == value) {
                return Err(Failure(1, format!(
                    "Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for {class}. Allowed values are Possible values: {{{choices}}} "
                )));
            }
        }
    }
    let number = |key: &str| -> HtsResult<Option<i32>> {
        args.get(key).map_or(Ok(None), |raw| {
            if raw == "null" {
                // Boxed Integer fields accept null. The matching predicate
                // interprets the cleared bound, including lazy unboxing of
                // ReadLengthReadFilter.maxReadLength.
                let alias = match key {
                    "maximum-mapping-quality" | "ambig-filter-bases" | "max-read-length" => {
                        return Ok(None);
                    }
                    "interval-padding" => "ip/interval-padding",
                    "interval-exclusion-padding" => "ixp/interval-exclusion-padding",
                    _ => key,
                };
                return Err(Failure(1, format!(
                    "Illegal argument value: Argument '{alias}' is not a nullable argument type."
                )));
            }
            parseInt(&JStr::from(raw)).map(Some).map_err(|_| Failure(1, format!(
                "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
            )))
        })
    };
    let _ = number("interval-padding")?;
    let _ = number("interval-exclusion-padding")?;
    values.bind_numbers(&number)?;
    // CollectInsertSizeMetricsSpark registers MappingQualityReadFilter(0).
    // A filter enabled from the command line uses the no-arg constructor.
    let mapping_default = defaults.contains(&"MappingQualityReadFilter");
    let min = number("minimum-mapping-quality")?
        .unwrap_or(if mapping_default { default_min } else { 10 });
    let max = number("maximum-mapping-quality")?.unwrap_or(i32::MAX);
    library::validate_dependencies(args, defaults)?;
    validateAndResolvePlugins(args, defaults)?;
    let bound = after_descriptor()?;
    library::validate_values(args, default_length.is_some())?;
    Ok((ResolvedReadFilters { defaults, min, max, default_length, values }, bound))
}

impl ResolvedReadFilters {
    pub(crate) fn predicates<'a>(
        &self, args: &'a ParsedArguments<'_>,
    ) -> HtsResult<Vec<Predicate<'a>>> {
        let defaults: &[&'static str] = if args.getDisableToolDefaultReadFilters() {
            &[]
        } else {
            self.defaults
        };
        let enabled = args.getUserEnabledReadFilterNames();
        let inverted = args.getUserEnabledInvertedReadFilterNames();
        let count = defaults.len() + enabled.len() + inverted.len();
        let mut filters = Vec::with_capacity(count.max(1));
        let make = |name: &str| Filter::parse_bound(
            name, args, self.min, self.max, self.default_length, Some(&self.values),
        );
        for &name in defaults {
            if !args.getUserDisabledReadFilterNames().iter().any(|n| n == name) {
                filters.push(Predicate::new(name, make(name)?, false));
            }
        }
        for (names, inverted) in [(enabled, false), (inverted, true)] {
            for name in names {
                if !inverted && filters.iter().any(|p| p.name == name) {
                    continue;
                }
                // Barclay reuses a discovered default instance even when the
                // user disables all defaults and explicitly re-enables it.
                filters.push(Predicate::new(name, make(name)?, inverted));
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
    withSparkReadFilters(args, defaults, 0, || Ok(())).map(|(filters, ())| filters)
}

/// Spark uses the same descriptor as ReadWalker, without rejection counters.
pub(crate) fn withSparkReadFilters<'a, T>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
    default_min: i32,
    after_descriptor: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<(Vec<(Filter<'a>, bool)>, T)> {
    let (filters, bound) = withResolvedReadFilters(
        args, defaults, default_min, None, after_descriptor,
    )?;
    Ok((filters.into_iter().map(|p| (p.filter, p.inverted)).collect(), bound))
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
    let mut filters = makeReadFilter(args, defaults)?;
    if let Some(value) = minimum {
        for predicate in &mut filters {
            if let Filter::MappingQuality(min, _) = &mut predicate.filter {
                *min = value;
            }
        }
    }
    traverse_with_predicates(args, filters, args.get("reference"), start, pre, apply, close)
}

/// Run already resolved filters without repeating argument validation or plugin setup.
pub(crate) fn traverse_with_predicates<T>(
    args: &ParsedArguments<'_>,
    filters: Vec<Predicate<'_>>,
    reference: Option<&str>,
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
) -> HtsResult<()> {
    let reference = reference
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
    traverse_source(args, source, filters, start, |source, filters, state| {
        source.traverse_with_transform(&regions, unmapped, filters, state, pre, apply)
    }, close)
}

/// ReadWalker startup for paths that accept --sequence-dictionary. Named
/// intervals survive through reader initialization and writer opening.
pub(crate) fn traverse_with_dictionary<T>(
    args: &ParsedArguments<'_>,
    filters: Vec<Predicate<'_>>,
    seconds_between_updates: f64,
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
) -> HtsResult<()> {
    use crate::gatk_tool_native::{
        load_master_for_reads, sequences, with_reference_dictionary, InputHeaders,
    };
    use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

    let master = load_master_for_reads(args)?;
    let prepare = |path: Option<&std::path::Path>, reference: Option<&SAMSequenceDictionary>| -> HtsResult<_> {
        let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
        let cache = bounded && args.get("disable-bam-index-caching") != Some("true");
        let stringency = args.get("read-validation-stringency").or(Some("SILENT")).filter(|v| *v != "null");
        let source = ReadsPathDataSource::newWithStringency(args, path, cache, stringency)?;
        let reads = source.getHeader().getSequenceDictionary();
        let (intervals, unmapped) = if !bounded {
            (Vec::new(), false)
        } else {
            // IntervalArgumentCollection caches the named intervals parsed
            // with the best available dictionary, even for a later reads query.
            let best = master.as_ref().or(reference).unwrap_or(reads);
            let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
            crate::required_interval_argument_collection::collectionWithFiles(&specs, args, best)?
                .getReadTraversalParameters(best)?
        };
        if (master.is_some() || reference.is_some())
            && args.get("disable-sequence-dictionary-validation") != Some("true")
        {
            let mut inputs = InputHeaders::forVariantWalker(master.as_ref(), reference)?;
            inputs.reads = Some(sequences(reads)?);
            inputs.has_cram = source.has_cram;
            inputs.validate_sequence_dictionaries(None, &[])?;
        }
        // ProgressMeter is initialized after validation and before ReadWalker
        // asks for indexes. Like the original comparison, reject NaN here.
        if !(seconds_between_updates > 0.0) {
            return Err(exception("java.lang.IllegalArgumentException",
                "secondsBetweenUpdates must be > 0.0"));
        }
        if !intervals.is_empty() || unmapped {
            source.requireTraversalIndexes()?;
        }
        Ok((source, intervals, unmapped))
    };
    let (mut source, intervals, unmapped) = match crate::queryname_sam::scalarGATKPath(args, "reference") {
        Some(raw) => {
            let reference = HtsPath::new(raw).map_err(super::input_error)?;
            let path = reference.toPath().map_err(super::input_error)?;
            with_reference_dictionary(path, |dict| prepare(Some(path), Some(dict)))?
        }
        None => prepare(None, None)?,
    };
    drop(master);
    if !unmapped && intervals.len() <= 1 {
        source.prepare_sam_input(args);
    }
    traverse_source(args, source, filters, start, |source, filters, state| {
        source.traverseIntervals(&intervals, unmapped, filters, state, apply)
    }, close)
}

fn traverse_source<'reads, 'filters, T>(
    args: &ParsedArguments<'_>,
    mut source: ReadsPathDataSource<'reads>,
    mut filters: Vec<Predicate<'filters>>,
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    visit: impl FnOnce(&mut ReadsPathDataSource<'reads>, &mut [Predicate<'filters>], &mut T) -> HtsResult<u64>,
    close: impl FnOnce(&mut T) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut state = start(source.getHeader())?;
    let result = super::filter_options::native::checkResolvedInstances(args)
        .and_then(|()| visit(&mut source, &mut filters, &mut state));
    let closed = close(&mut state);
    let total = result?;
    closed?;
    if matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG") {
        for p in &filters {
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
    Ok(())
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
