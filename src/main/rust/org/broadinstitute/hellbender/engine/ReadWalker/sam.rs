//! Shared ReadWalker lifecycle for tools that create a presorted SAM/BAM writer.
use super::{
    filter_options::native::validateAndResolvePlugins, library, setReadTraversalBounds, Filter,
    Predicate, ReadsPathDataSource, ARGS,
};
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{createSAMWriter, exception, run_cli, writer_error},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{FactorySAMFileWriter, SAMFileHeader, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsString, process::ExitCode};

fn makeReadFilter<'a>(
    args: &'a ParsedArguments<'_>,
    defaults: &'static [&'static str],
) -> HtsResult<Vec<Predicate<'a>>> {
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
        if let Some(raw) = args.get(key) {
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
    for key in [
        "interval-padding",
        "interval-exclusion-padding",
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
        if mapping_default { 0 } else { 10 },
    )?;
    let max = number("maximum-mapping-quality", i32::MAX)?;
    library::validate(args, mapping_default)?;
    validateAndResolvePlugins(args, defaults)?;
    let mut filters = Vec::new();
    if args.get("disable-tool-default-read-filters") != Some("true") {
        for &name in defaults {
            if args.values("disable-read-filter").iter().any(|n| n == name) {
                continue;
            }
            filters.push(Predicate::new(
                name,
                Filter::parse(name, args, min, max)?,
                false,
            ));
        }
    }
    for (key, inverted) in [("read-filter", false), ("inverted-read-filter", true)] {
        for name in args.values(key) {
            if !inverted && filters.iter().any(|p| p.name == name) {
                continue;
            }
            if !super::filter_options::NAMES.contains(&name.as_str()) {
                return Err(Failure(1, format!("Unrecognized read filter name: {name}")));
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
    ) -> HtsResult<FactorySAMFileWriter<'static>> {
        let header = header.tryClone().map_err(|e| exception(e.className(), e))?;
        createSAMWriter(Self::TOOL, Self::PRESORTED, header, args)
    }
    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        read: SAMRecord,
    ) -> HtsResult<()>;
    fn writerFailed(&self) -> bool {
        false
    }

    fn closeTool(writer: &mut FactorySAMFileWriter<'static>) -> HtsResult<()> {
        writer.close().map_err(writer_error)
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
    let mut filters = makeReadFilter(args, defaults)?;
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
    let mut state = start(source.getHeader())?;
    let result = source.traverse_owned(&regions, unmapped, &mut filters, &mut state, apply);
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
    run_cli(args, &specs, execute)
}
