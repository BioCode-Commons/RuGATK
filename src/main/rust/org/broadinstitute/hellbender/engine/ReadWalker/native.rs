//! ReadWalker traversal for read counters, FlagStat and CollectReadCounts.
//! Use one reader for the complete optimized interval list.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        QueryInterval, SAMRecord, SAMSequenceDictionary, SamInputResource, SamReaderFactory,
        SamReaderFactoryOption, ValidationStringency,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, fmt::Display, path::Path, process::ExitCode};

#[path = "../filters/ReadFilter.rs"]
pub(crate) mod read_filter;
#[path = "../filters/ReadFilterLibrary/native.rs"]
pub(crate) mod library;
#[path = "../ReadsPathDataSource/native.rs"]
mod reads_path_data_source;
pub(crate) use reads_path_data_source::ReadsPathDataSource;
#[path = "../../utils/read/SAMRecordToGATKReadAdapter/native.rs"]
mod adapter;
#[path = "../filters/flow/FlowBasedHmerBasedReadFilterHelper.rs"]
pub(crate) mod flow_hmer_helper;
#[path = "../filters/FragmentLengthReadFilter.rs"]
mod fragment_length_filter;
#[path = "../filters/flow/HmerQualitySymetricReadFilter.rs"]
pub(crate) mod hmer_quality;
#[path = "../filters/ReadLengthReadFilter.rs"]
mod read_length_filter;
#[path = "../filters/flow/FlowBasedTPAttributeSymetricReadFilter.rs"]
pub(crate) mod tp_symmetric;
#[path = "../filters/flow/FlowBasedTPAttributeValidReadFilter.rs"]
pub(crate) mod tp_valid;
#[path = "../filters/WellformedReadFilter/native.rs"]
mod wellformed;
#[path = "../filters/flow/WellformedFlowBasedReadFilter.rs"]
pub(crate) mod wellformed_flow;
pub(crate) use adapter::getLength;
pub(crate) use library::Filter;
pub(crate) use wellformed::mapped;
#[path = "../../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.rs"]
pub(crate) mod filter_options;
#[path = "sam.rs"]
pub(crate) mod sam;

use crate::read_filter_argument_definitions as rf;
pub(crate) const ARGS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required(),
    Spec::new("output", "O", false, false),
    Spec::new("read-index", "read-index", false, true),
    Spec::new("reference", "R", false, false),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new(rf::READ_FILTER_LONG_NAME, rf::READ_FILTER_SHORT_NAME, false, true),
    Spec::new(rf::INVERTED_READ_FILTER_LONG_NAME, rf::INVERTED_READ_FILTER_SHORT_NAME, false, true),
    Spec::new(rf::DISABLE_READ_FILTER_LONG_NAME, rf::DISABLE_READ_FILTER_SHORT_NAME, false, true),
    Spec::new(rf::DISABLE_TOOL_DEFAULT_READ_FILTERS, "", true, false),
    Spec::new(rf::MINIMUM_MAPPING_QUALITY_NAME, "", false, false),
    Spec::new(rf::MAXIMUM_MAPPING_QUALITY_NAME, "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("add-output-sam-program-record", "", true, false),
    Spec::new("add-output-vcf-command-line", "", true, false),
];

fn input_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}
fn bad_record(reason: impl Display) -> Failure {
    Failure(3, reason.to_string())
}
fn unsupported(reason: &str) -> Failure {
    Failure(69, format!("Native ReadWalker cannot yet honor {reason}"))
}

// OptionalTextOutputArgumentCollection.print deliberately omits the newline.
pub(crate) fn print(output: Option<&str>, count: impl Display) -> HtsResult<()> {
    if let Some(path) = output {
        let spec = HtsPath::new(path).map_err(input_error)?;
        std::fs::write(spec.toPath().map_err(input_error)?, count.to_string())
            .map_err(|_| input_error(path))?;
    }
    Ok(())
}

fn number(args: &ParsedArguments<'_>, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map_or(Ok(default), |s| {
        s.parse::<i32>()
            .map_err(|_| input_error(format!("Invalid value for {key}: {s}")))
    })
}

pub(crate) struct Predicate<'a> {
    name: &'a str,
    filter: Filter<'a>,
    inverted: bool,
    rejected: u64,
}

impl<'a> Predicate<'a> {
    pub(crate) fn new(name: &'a str, filter: Filter<'a>, inverted: bool) -> Self {
        Self {
            name,
            filter,
            inverted,
            rejected: 0,
        }
    }
}

pub(crate) fn intervals(
    specs: &[String],
    dict: &SAMSequenceDictionary,
    padding: i32,
    exclude: bool,
) -> HtsResult<(Vec<QueryInterval>, bool)> {
    let mut regions = Vec::new();
    let mut unmapped = false;
    for raw in specs {
        if raw.contains(';') {
            return Err(Failure(1, format!("Argument -L {raw} has a bad value: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead.")));
        }
        if Path::new(raw).exists() {
            return Err(unsupported("interval files"));
        }
        let spec = raw.trim_matches(|ch| ch <= ' ');
        if spec.eq_ignore_ascii_case("unmapped") {
            if exclude {
                return Err(input_error("-XL unmapped is not currently supported"));
            }
            unmapped = true;
            continue;
        }
        // GenomeLocParser and IntervalUtils.getResolvedIntervals consider
        // both the complete contig name and a suffix after the final colon.
        let malformed = |message: &str| {
            input_error(format!(
            "Badly formed genome unclippedLoc: Failed to parse Genome Location string: {spec}: {message}"
        ))
        };
        if spec.is_empty() {
            return Err(malformed("intervalQueryString should not be empty"));
        }
        let mut found = dict
            .getSequence(spec)
            .map(|seq| (seq, 1, seq.getSequenceLength()));
        if let Some((_, _, length)) = found {
            SimpleInterval::validatePositions(Some(spec), 1, length)
                .map_err(|e| malformed(&e.message))?;
        }
        if let Some((name, suffix)) = spec.rsplit_once(':') {
            if let Some(seq) = dict.getSequence(name) {
                let num = |s: &str| SimpleInterval::parsePositionThrowOnFailure(Some(s));
                let positions = if let Some(start) = suffix.strip_suffix('+') {
                    num(start).map(|start| (start, seq.getSequenceLength()))
                } else if let Some((start, end)) = suffix.rsplit_once('-') {
                    num(start).and_then(|start| num(end).map(|end| (start, end)))
                } else {
                    num(suffix).map(|start| (start, start))
                };
                match positions {
                    Ok((start, end)) if SimpleInterval::isValid(Some(name), start, end) => {
                        if found.is_some() {
                            return Err(input_error(format!(
                                "Badly formed genome unclippedLoc: The query interval \"{spec}\" is ambiguous and can be interpreted as a query against more than one contig: \"{spec} or {name}\". The ambiguity can be resolved by providing the interval in a BED file (using zero-based, half-open coordinates)."
                            )));
                        }
                        found = Some((seq, start, end));
                    }
                    Ok((start, end)) if found.is_none() => {
                        SimpleInterval::validatePositions(Some(name), start, end).map_err(|e| malformed(&e.message))?;
                    }
                    Err(e) if found.is_none() => return Err(malformed(&e.message)),
                    Err(_) => eprintln!("The query interval string \"{spec}\" is interpreted as a query against the contig named \"{spec}\", but may have been intended as an (accidentally malformed) query against the contig named \"{name}\""),
                    _ => {}
                }
            }
        }
        let (seq, start, end) = found.ok_or_else(|| input_error(format!(
            "Badly formed genome unclippedLoc: Query interval \"{spec}\" is not valid for this input."
        )))?;
        let len = seq.getSequenceLength();
        let end = if end == i32::MAX { len } else { end };
        if len > 0 && end > len {
            return Err(input_error(format!(
                "Badly formed genome unclippedLoc: Parameters to GenomeLocParser are incorrect:The genome loc coordinates {start}-{end} exceed the contig size ({len})"
            )));
        }
        regions.push(
            QueryInterval::new(
                seq.getSequenceIndex(),
                start.saturating_sub(padding).max(1),
                if len == 0 {
                    end
                } else {
                    end.saturating_add(padding).min(len)
                },
            )
            .map_err(input_error)?,
        );
    }
    Ok((QueryInterval::optimizeIntervals(&mut regions), unmapped))
}

// IntervalUtils.loadIntervals pads each -L argument before intersecting.
// The local string parser accepts one region or "unmapped" per argument.
// Intersect before optimizeIntervals, which would otherwise join adjacent
// arguments and conceal an empty intersection.
fn intersect_intervals(
    specs: &[String],
    dict: &SAMSequenceDictionary,
    padding: i32,
) -> HtsResult<(Vec<QueryInterval>, bool)> {
    let mut current: Option<QueryInterval> = None;
    let mut unmapped = false;
    for (i, spec) in specs.iter().enumerate() {
        let (mut next, is_unmapped) = intervals(std::slice::from_ref(spec), dict, padding, false)?;
        if i == 0 {
            current = next.pop();
            unmapped = is_unmapped;
            continue;
        }
        if unmapped && is_unmapped {
            continue;
        }
        if let (Some(a), Some(b)) = (current.as_mut(), next.pop()) {
            if a.referenceIndex == b.referenceIndex && a.start <= b.end && b.start <= a.end {
                a.start = a.start.max(b.start);
                a.end = a.end.min(b.end);
                continue;
            }
        }
        return Err(Failure(1, format!(
            "Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection",
            specs.join(", ")
        )));
    }
    Ok((current.into_iter().collect(), unmapped))
}

// Subtract the union of -XL intervals before querying. Applying a read-level
// exclusion here would incorrectly drop reads that span either boundary.
pub(crate) fn setReadTraversalBounds(
    args: &ParsedArguments<'_>,
    dict: &SAMSequenceDictionary,
) -> HtsResult<(Vec<QueryInterval>, bool)> {
    let padding = number(args, "interval-padding", 0)?.max(0);
    let excluded_padding = number(args, "interval-exclusion-padding", 0)?.max(0);
    // An occurrence of -L (or -XL) can describe a group of intervals.
    // Preserve each group until padding and set operations have finished,
    // and keep the separate traversal pass for unplaced reads.
    let specs = args.values("intervals");
    let has_file = specs
        .iter()
        .chain(args.values("exclude-intervals"))
        .any(|raw| {
            let lower = raw.to_ascii_lowercase();
            let name = lower.strip_suffix(".gz").unwrap_or(&lower);
            lower.ends_with(".list")
                || lower.ends_with(".intervals")
                || name.ends_with(".bed")
                || name.ends_with(".interval_list")
                || name.ends_with(".vcf")
        });
    if has_file {
        let specs = specs.iter().map(String::as_str).collect::<Vec<_>>();
        let (intervals, unmapped) =
            crate::required_interval_argument_collection::collectionWithFiles(&specs, args, dict)?
                .getReadTraversalParameters(dict)?;
        let mut regions = intervals
            .iter()
            .map(|range| {
                QueryInterval::new(
                    dict.getSequenceIndex(range.getContig()),
                    range.getStart(),
                    range.getEnd(),
                )
                .map_err(input_error)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        return Ok((QueryInterval::optimizeIntervals(&mut regions), unmapped));
    }
    // Both merging rules feed SamReaderQueryingIterator.prepareQueryIntervals,
    // which coalesces abutting regions for the final overlap query.
    if !matches!(
        args.get("interval-merging-rule"),
        None | Some("ALL" | "OVERLAPPING_ONLY")
    ) {
        return Err(unsupported("invalid interval merging rule"));
    }
    let (mut regions, unmapped) = match args.get("interval-set-rule") {
        None | Some("UNION") => intervals(args.values("intervals"), dict, padding, false)?,
        Some("INTERSECTION") => intersect_intervals(args.values("intervals"), dict, padding)?,
        _ => return Err(unsupported("invalid interval set rule")),
    };
    if args.values("exclude-intervals").is_empty() {
        return Ok((regions, unmapped));
    }
    let (exclusions, _) = intervals(
        args.values("exclude-intervals"),
        dict,
        excluded_padding,
        true,
    )?;
    if args.values("intervals").is_empty() {
        for seq in dict.getSequences() {
            regions.push(
                QueryInterval::new(seq.getSequenceIndex(), 1, seq.getSequenceLength())
                    .map_err(input_error)?,
            );
        }
    }
    let mut result = Vec::new();
    for region in regions {
        let mut first = i64::from(region.start);
        let index = region.referenceIndex;
        let begin = exclusions.partition_point(|x| {
            x.referenceIndex < index || (x.referenceIndex == index && x.end < region.start)
        });
        for x in &exclusions[begin..] {
            if x.referenceIndex != index || x.start > region.end {
                break;
            }
            if i64::from(x.start) > first {
                result.push(QueryInterval {
                    start: first as i32,
                    end: x.start - 1,
                    ..region
                });
            }
            first = i64::from(x.end) + 1;
        }
        if first <= i64::from(region.end) {
            result.push(QueryInterval {
                start: first as i32,
                ..region
            });
        }
    }
    if result.is_empty() && !unmapped {
        return Err(Failure(1, format!(
            "Argument -L,-XL has a bad value: [{}], [{}]. The intervals specified for exclusion with -XL removed all territory specified by -L.",
            args.values("intervals").join(", "), args.values("exclude-intervals").join(", ")
        )));
    }
    Ok((result, unmapped))
}

fn traverse<T, E: Display>(
    reads: impl Iterator<Item = Result<SAMRecord, E>>,
    filter: &mut read_filter::ReadFilter<'_, Predicate<'_>>,
    already_checked: bool,
    count: &mut T,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()>,
    apply: impl Fn(&mut T, SAMRecord) -> HtsResult<()>,
    stop: impl Fn(&T, &SAMRecord) -> bool,
) -> HtsResult<(u64, bool)> {
    let mut total = 0;
    for record in reads {
        let mut read = record.map_err(bad_record)?;
        pre(&mut read)?;
        total += 1;
        if !filter.test(&read)? {
            continue;
        }
        if stop(count, &read) {
            return Ok((total, true));
        }
        // ReadWalker.getReadInterval checks the alignment even if every
        // filter is disabled. These tools do not consume a reference context.
        if !already_checked && wellformed::mapped(&read) {
            read.getAlignmentEnd().map_err(bad_record)?;
        }
        apply(count, read)?;
    }
    Ok((total, false))
}

/// Open one local alignment source; each call creates an independent
/// iterator owner. Dictionary validation and traversal bounds belong to
/// the tool because they may involve more than one input.
pub(crate) fn open_reader(
    input: &str,
    index: Option<&str>,
    reference: Option<&Path>,
    stringency: &str,
    cache_index: bool,
) -> HtsResult<ruhtsjdk::htsjdk::samtools::FactorySamReader<'static>> {
    let source = HtsPath::new(input).map_err(input_error)?;
    open_source(
        &source,
        input,
        index,
        reference,
        stringency,
        cache_index,
        true,
    )
}

fn open_source(
    source: &HtsPath,
    _input: &str,
    index: Option<&str>,
    reference: Option<&Path>,
    stringency: &str,
    cache_index: bool,
    warn_index_resolution: bool,
) -> HtsResult<ruhtsjdk::htsjdk::samtools::FactorySamReader<'static>> {
    // GATKTool requires a reference at startup for CRAM, including when
    // no record would have reached the traversal or passed the filters.
    let has_cram = source.isCram();
    if has_cram && reference.is_none() {
        return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let path = source.toPath().map_err(input_error)?;
    if !path.exists() {
        return Err(input_error(format!(
            "Couldn't read file. Error was: {} with exception: Cannot read non-existent file: {}",
            path.display(), source.getURIString()
        )));
    }
    // ReadsPathDataSource delegates format detection to SamReaderFactory.
    // In particular, gzip SAM and extensionless inputs are identified by
    // their contents. Keep GATKTool's CRAM reference check above.
    let mut factory = SamReaderFactory::makeDefault();
    if let Some(config) = crate::config_factory_native::getGATKConfig() {
        factory.setUseAsyncIo(config.get("samjdk.use_async_io_read_samtools") == "true");
    }
    if let Some(reference) = reference {
        factory.referenceSequence(reference).map_err(input_error)?;
    }
    factory.setValidationStringency(match stringency {
        "SILENT" => ValidationStringency::SILENT,
        "LENIENT" => ValidationStringency::LENIENT,
        "STRICT" => ValidationStringency::STRICT,
        "null" => {
            return Err(Failure(3, "java.lang.IllegalArgumentException: null validationStringency not allowed".into()));
        }
        other => {
            return Err(input_error(format!(
                "Unknown read validation stringency {other}"
            )))
        }
    });
    if cache_index {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    if let Some(index) = index {
        let mut resource = SamInputResource::ofPath(path);
        let index = HtsPath::new(index).map_err(input_error)?;
        let index = index.toPath().map_err(input_error)?;
        resource.indexPath(index);
        let reader = factory.openResource(resource).map_err(|err| {
            // HTSJDK opens the explicit CRAM index during reader creation.
            // Leave BAM's lazy index behavior and other I/O errors untouched.
            use ruhtsjdk::htsjdk::samtools::{SamReaderError, SamReaderFactoryError};
            if has_cram
                && matches!(&err, SamReaderFactoryError::Reader(SamReaderError::Io(io))
                    if io.kind() == std::io::ErrorKind::NotFound)
                && matches!(index.try_exists(), Ok(false))
            {
                let cause = format!("java.io.FileNotFoundException: {} (No such file or directory)", index.display());
                return bad_record(format!(
                    "htsjdk.samtools.util.RuntimeIOException: {cause}\nCaused by: {cause}"
                ));
            }
            bad_record(err)
        })?;
        // Java File.lastModified() returns 0 for a missing explicit index.
        // Existing stale indices are handled by RuHTSJDK. An unbounded
        // iterator still works and only an actual query needs the file.
        if source.isBam() && index.try_exists().is_ok_and(|exists| !exists) {
            if let (Ok(index), Ok(bam)) = (std::path::absolute(index), std::path::absolute(path)) {
                eprintln!(
                    "WARNING: BAM index file {} is older than BAM {}",
                    index.display(),
                    bam.display()
                );
            }
        }
        Ok(reader)
    } else if !warn_index_resolution {
        // Preserve SamReaderFactory.openPath's sibling/target lookup order.
        // SamFiles emits a Log.warn for a symlink fallback, which GATK
        // suppresses at ERROR. Do not suppress index IO errors.
        let mut resource = SamInputResource::ofPath(path);
        if let Some(index) =
            ruhtsjdk::htsjdk::samtools::SamFiles::findIndexWithWarning(path, |_| {})
        {
            resource.indexPath(index);
        }
        factory.openResource(resource).map_err(bad_record)
    } else {
        factory.openPath(path).map_err(bad_record)
    }
}

fn run<T: Default, R: Display>(
    args: &ParsedArguments<'_>,
    mut filters: Vec<Predicate<'_>>,
    apply: impl Fn(&mut T, &SAMRecord) -> HtsResult<()> + Copy,
    onTraversalSuccess: impl Fn(T, Option<&str>, bool) -> HtsResult<R>,
) -> HtsResult<()> {
    let info = crate::command_line_program_native::infoEnabled();
    let ref_source = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(input_error)?;
    let ref_path = ref_source
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(input_error)?;
    let reference = ref_path
        .map(crate::gatk_tool_native::initialize_reference)
        .transpose()?;
    let mut source = ReadsPathDataSource::new(args, ref_path)?;
    let dict = source.getHeader().getSequenceDictionary();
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
    let (regions, unmapped) = setReadTraversalBounds(args, dict)?;
    source.setTraversalBounds(&regions, unmapped)?;
    let mut count = T::default();
    let total = source.traverse(&regions, unmapped, &mut filters, &mut count, apply)?;
    if info {
        for filter in &filters {
            eprintln!(
                "{} read(s) filtered by: {}{} ",
                filter.rejected,
                if filter.inverted { "NOT " } else { "" },
                filter.name
            );
        }
        if filters.len() > 1 {
            let rejected = filters.iter().map(|p| p.rejected).sum::<u64>();
            eprintln!("{rejected} total reads filtered out of {total} reads processed");
        }
    }
    let result = onTraversalSuccess(count, args.get("output"), info)?;
    println!("Tool returned:\n{result}");
    Ok(())
}

fn execute(tool: &str, args: &[String]) -> HtsResult<()> {
    use crate::{command_line_program_native, main_program::ToolUsage};
    let usage = match tool {
        "CountReads" => ToolUsage::CountReads,
        "CountBases" => ToolUsage::CountBases,
        "FlagStat" => ToolUsage::FlagStat,
        _ => return Err(unsupported(tool)),
    };
    let mut specs = ARGS.to_vec();
    // Barclay resolves read-filter names before checking for a missing
    // input. Keep the selected filters so usage can omit inactive groups.
    specs[0].required = false;
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(args)
        .map_err(|e| {
            usage.print_parse_error_usage();
            Failure(1, e.to_string())
        })?;
    if usage.handle_special_arguments(&parsed)? {
        return Ok(());
    }
    // A literal null for a required collection is a conversion error, even
    // if another -I follows it. The expanded collection loses that occurrence.
    let mut inputs = parsed.occurrences().filter(|(name, _)| *name == "input");
    if let Some(index) = inputs.position(|(_, value)| value == Some("null")) {
        // NamedArgumentDefinition warns once, before failing on the first
        // null and before the requested log level takes effect.
        if index != 0 {
            if let Some(warning) = parsed.warnings.iter().find(|s| s.ends_with(": I/input.")) {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
        }
        usage.print_parse_error_usage();
        return Err(Failure(1, r#"Non "null" value must be provided for 'I/input'"#.into()));
    }
    command_line_program_native::withVerbosity(parsed.get("verbosity"), || {
        let resolved = sam::resolveReadFiltersWithStringency(
            &parsed, &["WellformedReadFilter"], 0, None,
            parsed.get("read-validation-stringency"), false,
        )?;
        if parsed.values("input").is_empty() {
            return Err(Failure(1, "Argument input was missing: Argument 'input' is required".into()));
        }
        let filters = resolved.predicates(&parsed)?;
        command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
        // Errors after binding retain only the active read-filter arguments.
        let result = match usage {
            ToolUsage::CountReads => run(
                &parsed, filters,
                crate::count_reads_native::apply,
                crate::count_reads_native::onTraversalSuccess,
            ),
            ToolUsage::CountBases => run(
                &parsed, filters,
                crate::count_bases_native::apply,
                crate::count_bases_native::onTraversalSuccess,
            ),
            ToolUsage::FlagStat => run(
                &parsed, filters,
                crate::flag_stat_native::apply,
                crate::flag_stat_native::onTraversalSuccess,
            ),
            _ => unreachable!(),
        };
        Ok(result.inspect_err(|e| usage.print_read_interval_error_usage(&parsed, e)))
    }).inspect_err(|e| sam::ReadToolOptions::binding_error(&parsed, usage, e))?
}

/// Direct library calls bypass Main's version and usage dispatch.
/// Header-only commands must not open a record iterator.
pub(crate) fn run_command(tool: &str, args: &[String]) -> HtsResult<()> {
    crate::main_program::namedRequest(tool, args)
        .unwrap_or_else(|| match tool {
            "GetSampleName" => crate::get_sample_name_native::COMMAND.execute(args),
            "PrintReadsHeader" => crate::print_reads_header_native::COMMAND.execute(args),
            _ => execute(tool, args),
        })
}

pub(crate) fn run_os(tool: &str, argv: &[OsString]) -> ExitCode {
    let result = argv
        .iter()
        .map(|s| {
            s.to_str()
                .map(str::to_owned)
                .ok_or_else(|| input_error("Non-UTF-8 read argument"))
        })
        .collect::<HtsResult<Vec<_>>>()
        .and_then(|args| execute(tool, &args));
    crate::variant_walker::native::report(result)
}

pub(crate) fn wellformedReadFilter(
    read: &SAMRecord,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<bool> {
    wellformed::test(read, dictionary)
}
