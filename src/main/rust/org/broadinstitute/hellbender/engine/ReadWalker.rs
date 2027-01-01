//! ReadWalker traversal for read counters, FlagStat and CollectReadCounts.
//! Use one reader for the complete optimized interval list.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    interval_set_rule::IntervalSetRule,
    optional_reference_input_argument_collection::OptionalReferenceInputArgumentCollection,
    optional_text_output_argument_collection::OptionalTextOutputArgumentCollection,
    progress_meter::ProgressMeter,
    queryname_sam::scalarGATKPath,
    read_input_argument_collection::BoundReadPaths,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    required_interval_argument_collection::ReadIntervalOptions,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        QueryInterval, ReadLengthProjection, SAMRecord, SAMSequenceDictionary, SamInputResource, SamReaderFactory,
        SamReaderFactoryOption, ValidationStringency,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, fmt::Display, path::Path, process::ExitCode};

#[path = "filters/ReadFilter.rs"]
pub(crate) mod read_filter;
#[path = "filters/CountingReadFilter.rs"]
mod counting_read_filter;
#[path = "filters/ReadFilterLibrary.rs"]
pub(crate) mod library;
#[path = "ReadsPathDataSource.rs"]
mod reads_path_data_source;
pub(crate) use reads_path_data_source::ReadsPathDataSource;
#[path = "../utils/read/SAMRecordToGATKReadAdapter.rs"]
mod adapter;
#[path = "filters/flow/FlowBasedHmerBasedReadFilterHelper.rs"]
pub(crate) mod flow_hmer_helper;
#[path = "filters/FragmentLengthReadFilter.rs"]
mod fragment_length_filter;
#[path = "filters/flow/HmerQualitySymetricReadFilter.rs"]
pub(crate) mod hmer_quality;
#[path = "filters/ReadLengthReadFilter.rs"]
mod read_length_filter;
#[path = "filters/flow/FlowBasedTPAttributeSymetricReadFilter.rs"]
pub(crate) mod tp_symmetric;
#[path = "filters/flow/FlowBasedTPAttributeValidReadFilter.rs"]
pub(crate) mod tp_valid;
#[path = "filters/WellformedReadFilter.rs"]
mod wellformed;
#[path = "filters/flow/WellformedFlowBasedReadFilter.rs"]
pub(crate) mod wellformed_flow;
pub(crate) use adapter::getLength;
pub(crate) use library::Filter;
pub(crate) use wellformed::mapped;
#[path = "../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.rs"]
pub(crate) mod filter_options;
#[path = "ReadWalker/sam.rs"]
pub(crate) mod sam;

use crate::read_filter_argument_definitions as rf;
pub(crate) const SEQUENCE_DICTIONARY: Spec<'static> =
    Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable();

pub(crate) const ARGS: &[Spec<'static>] = &[
    crate::required_read_input_argument_collection::INPUT,
    crate::optional_text_output_argument_collection::OUTPUT,
    crate::read_input_argument_collection::READ_INDEX,
    crate::optional_reference_input_argument_collection::REFERENCE,
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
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
// Lazy BAM decoding can fail while a filter or counter asks for the end.
// Keep the exception class reported by the reader for an illegal CIGAR.
fn alignment_end_failure(err: ruhtsjdk::htsjdk::samtools::SAMRecordError) -> Failure {
    if matches!(err, ruhtsjdk::htsjdk::samtools::SAMRecordError::IllegalArgument(_)) {
        bad_record(format!("{}: {err}", err.className()))
    } else {
        bad_record(err)
    }
}
fn unsupported(reason: &str) -> Failure {
    Failure(69, format!("Native ReadWalker cannot yet honor {reason}"))
}

fn number(args: &ParsedArguments<'_>, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map_or(Ok(default), |s| {
        crate::apply_bqsr_unique_arguments::integer(key, s)
    })
}

pub(crate) use counting_read_filter::CountingReadFilter as Predicate;

#[derive(Clone, Copy, PartialEq, Eq)]
enum IntervalSource {
    Include,
    IncludeOverlappingOnly,
    Exclude,
    Filter,
}

fn intervals(
    specs: &[String],
    dict: &SAMSequenceDictionary,
    padding: i32,
    source: IntervalSource,
) -> HtsResult<(Vec<QueryInterval>, bool)> {
    let mut regions = Vec::new();
    let mut unmapped = false;
    let mut append = |raw: &str| -> HtsResult<()> {
        let spec = raw.trim_matches(|ch| ch <= ' ');
        if spec.eq_ignore_ascii_case("unmapped") {
            if source == IntervalSource::Exclude {
                return Err(input_error("-XL unmapped is not currently supported"));
            }
            unmapped = true;
            return Ok(());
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
        Ok(())
    };
    for raw in specs {
        if raw.contains(';') {
            return Err(Failure(1, format!("Argument -L {raw} has a bad value: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead.")));
        }
        // Traversal file arguments were already handled by ReadIntervalOptions.
        // The read filter instead loads its own files lazily, in argument order.
        // A row inside a file is a coordinate, never a nested file argument.
        if source == IntervalSource::Filter {
            if let Some(rows) = crate::required_interval_argument_collection::expandFile(raw, dict)? {
                for row in rows {
                    append(&row)?;
                }
                continue;
            }
        }
        if Path::new(raw).exists() {
            return Err(unsupported("interval files"));
        }
        append(raw)?;
    }
    if source == IntervalSource::IncludeOverlappingOnly {
        // IntervalUtils.mergeIntervalLocations merges overlaps at this
        // stage. Adjacent intervals must still be checked independently
        // against the end of each input's sequence.
        regions.sort_unstable_by(|a, b| a.compareTo(b).cmp(&0));
        regions.dedup_by(|next, previous| {
            if !previous.overlaps(next) {
                return false;
            }
            previous.end = if previous.end == 0 || next.end == 0 {
                0
            } else {
                previous.end.max(next.end)
            };
            true
        });
        return Ok((regions, unmapped));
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
        let (mut next, is_unmapped) =
            intervals(std::slice::from_ref(spec), dict, padding, IntervalSource::Include)?;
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
    boundReadTraversal(args, dict, ReadIntervalOptions::bind(args)?, false)
}

fn boundReadTraversal(
    args: &ParsedArguments<'_>,
    dict: &SAMSequenceDictionary,
    options: ReadIntervalOptions,
    multiple_readers: bool,
) -> HtsResult<(Vec<QueryInterval>, bool)> {
    // ReadsPathDataSource filters by the local dictionary before each
    // SamReaderQueryingIterator coalesces adjacent intervals.
    let keep_adjacent = multiple_readers
        && args.get("interval-merging-rule") == Some("OVERLAPPING_ONLY");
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
        let (intervals, unmapped) = options.resolve(args, dict)?;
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
        if keep_adjacent {
            // The file resolver has already merged overlapping rows.
            return Ok((regions, unmapped));
        }
        return Ok((QueryInterval::optimizeIntervals(&mut regions), unmapped));
    }
    let padding = options.getIntervalPadding();
    let (mut regions, unmapped) = match options.getIntervalSetRule() {
        IntervalSetRule::UNION if keep_adjacent => {
            intervals(specs, dict, padding, IntervalSource::IncludeOverlappingOnly)?
        }
        IntervalSetRule::UNION => intervals(specs, dict, padding, IntervalSource::Include)?,
        IntervalSetRule::INTERSECTION => intersect_intervals(specs, dict, padding)?,
    };
    if args.values("exclude-intervals").is_empty() {
        return Ok((regions, unmapped));
    }
    let (exclusions, _) = intervals(
        args.values("exclude-intervals"),
        dict,
        options.getIntervalExclusionPadding(),
        IntervalSource::Exclude,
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
            read.getAlignmentEnd().map_err(alignment_end_failure)?;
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
    open_bound_reader(&source, index, reference, stringency, cache_index)
}

pub(crate) fn open_bound_reader(
    source: &HtsPath,
    index: Option<&str>,
    reference: Option<&Path>,
    stringency: &str,
    cache_index: bool,
) -> HtsResult<ruhtsjdk::htsjdk::samtools::FactorySamReader<'static>> {
    let index = index.map(HtsPath::new).transpose().map_err(input_error)?;
    if source.isCram() && reference.is_none() {
        return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let path = source.toPath().map_err(crate::gatk_path::inputPathFailure)?;
    let index = index.as_ref().map(IOPath::toPath).transpose()
        .map_err(crate::gatk_path::inputPathFailure)?;
    open_source(
        source,
        path,
        index,
        reference,
        stringency,
        cache_index,
        true,
        false,
    )
}

/// Open each explicit index together with its own source. Only a successful
/// BAM open can produce the missing-index warning.
pub(crate) fn openExplicitIndex(
    factory: &SamReaderFactory,
    source: &HtsPath,
    path: &Path,
    index: &Path,
    policy: Option<ValidationStringency>,
) -> HtsResult<ruhtsjdk::htsjdk::samtools::FactorySamReader<'static>> {
    let reader = factory.openLocalPathWithValidationStringency(path, Some(index), policy).map_err(|err| {
        // HTSJDK opens the explicit CRAM index during reader creation.
        // Leave BAM's lazy index behavior and other I/O errors untouched.
        if source.isCram() {
            if let Some(cause) = crate::indexed_bam_source::explicitCramIndexCause(index, &err) {
                return bad_record(format!(
                    "htsjdk.samtools.util.RuntimeIOException: {cause}\nCaused by: {cause}"
                ));
            }
        }
        if policy.is_none() {
            bad_record(format!("{}: {err}", err.className()))
        } else {
            bad_record(err)
        }
    })?;
    // Java File.lastModified() returns 0 for a missing explicit index.
    // Existing stale indices are handled by RuHTSJDK. An unbounded
    // iterator still works and only an actual query needs the file.
    if source.isBam() {
        crate::indexed_bam_source::warnUnavailableBamIndex(path, index);
    }
    Ok(reader)
}

fn open_source(
    source: &HtsPath,
    path: &Path,
    index: Option<&Path>,
    reference: Option<&Path>,
    stringency: &str,
    cache_index: bool,
    warn_index_resolution: bool,
    local_regions: bool,
) -> HtsResult<ruhtsjdk::htsjdk::samtools::FactorySamReader<'static>> {
    // Both callers check for a required CRAM reference before resolving
    // the input and index paths.
    crate::indexed_bam_source::require_readable(path)?;
    // ReadsPathDataSource delegates format detection to SamReaderFactory.
    // In particular, gzip SAM and extensionless inputs are identified by
    // their contents. Keep GATKTool's CRAM reference check above.
    let mut factory = SamReaderFactory::makeDefault();
    if let Some(config) = crate::config_factory_native::getGATKConfig() {
        factory.setUseAsyncIo(config.samjdk_use_async_io_read_samtools());
    }
    if let Some(reference) = reference {
        if local_regions && source.isCram() {
            factory.localReferenceRegions(reference).map_err(input_error)?;
        } else {
            factory.referenceSequence(reference).map_err(input_error)?;
        }
    }
    if cache_index {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    let policy = match stringency {
        "SILENT" => ValidationStringency::SILENT,
        "LENIENT" => ValidationStringency::LENIENT,
        "STRICT" => ValidationStringency::STRICT,
        "null" => {
            // An explicitly cleared setting is checked by the header codec,
            // after format detection and opening the original input.
            use ruhtsjdk::htsjdk::samtools::SamFiles;
            if let Some(index) = index {
                return openExplicitIndex(&factory, source, path, index, None);
            }
            let discovered = if warn_index_resolution {
                SamFiles::findIndex(path)
            } else {
                SamFiles::findIndexWithWarning(path, |_| {})
            };
            return factory
                .openLocalPathWithValidationStringency(path, discovered.as_deref(), None)
                .map_err(|err| bad_record(format!("{}: {err}", err.className())));
        }
        other => {
            return Err(input_error(format!(
                "Unknown read validation stringency {other}"
            )))
        }
    };
    factory.setValidationStringency(policy);
    if let Some(index) = index {
        openExplicitIndex(&factory, source, path, index, Some(policy))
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

/// A reference is constructed during binding, then shared by the reader
/// and any output writer. Provider access belongs to command startup.
pub(crate) struct TraversalPaths<'a> {
    reads: BoundReadPaths<'a>,
    reference: &'a OptionalReferenceInputArgumentCollection,
    master: Option<crate::gatk_path::GATKPath<'a>>,
    seconds: f64,
    intervals: ReadIntervalOptions,
}

pub(crate) struct ReadArguments<'a, T, Ref = OptionalReferenceInputArgumentCollection> {
    parsed: &'a ParsedArguments<'a>,
    pub(crate) reads: BoundReadPaths<'a>,
    pub(crate) reference: Ref,
    pub(crate) master: Option<crate::gatk_path::GATKPath<'a>>,
    pub(crate) output: T,
    pub(crate) intervals: ReadIntervalOptions,
    pub(crate) mapping: (i32, i32),
    verbosity: Option<ruhtsjdk::htsjdk::samtools::util::LogLevel>,
    pub(crate) policy: Option<ValidationStringency>,
    temp: Option<crate::gatk_path::GATKPath<'a>>,
    pub(crate) seconds: f64,
    retries: i32,
}

/// CommandLineProgram builds a StringHeader before setting the log level
/// or checking temporary storage. Inspect supplied values without building
/// or formatting a second copy of the full command on every invocation.
fn checkReadHeader(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let check = |value: &str| {
        ruhtsjdk::htsjdk::samtools::util::StringUtil::assertCharactersNotInString(value, &['\n'])
            .map(|_| ())
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
    };
    for (key, value) in args.occurrences() {
        let Some(value) = value else { continue };
        if !value.as_bytes().contains(&b'\n') { continue; }
        // Parsed floating-point fields display their normalized numeric
        // spelling, even when the original operand had trailing whitespace.
        if matches!(key, "seconds-between-progress-updates" | rf::AMBIGUOUS_FILTER_FRACTION_NAME
            | rf::SOFT_CLIPPED_RATIO_THRESHOLD | rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD
            | rf::READ_FILTER_TAG_COMP)
        {
            continue;
        }
        // An expansion file makes Barclay display the full original list.
        // Otherwise an explicit clear removes earlier collection values.
        if args.clearedGroups(key).next().is_some()
            && !args.values(key).iter().any(|v| v == value)
            && !args.originalCommandLineValues(key).any(|v| v.ends_with(".list") || v.ends_with(".args"))
        {
            continue;
        }
        check(value)?;
    }
    if let Some(config) = crate::config_factory_native::getGATKConfig() {
        for key in ["output-cram-version", "gcs-project-for-requester-pays"] {
            if !args.has(key) {
                if let Some(value) = crate::config_factory_native::argumentDefault(&config, key) {
                    check(value)?;
                }
            }
        }
    }
    Ok(())
}

impl<T, Ref> ReadArguments<'_, T, Ref> {
    pub(crate) fn start<R>(
        self, tool: &str, run: impl FnOnce(Self, Option<&Path>) -> HtsResult<R>,
    ) -> HtsResult<R> {
        checkReadHeader(self.parsed)?;
        crate::logging_utils::withBoundVerbosity(self.verbosity, || {
            let temp = crate::command_line_program_native::checkedBoundTempPath(
                self.temp.as_ref().map(crate::gatk_path::GATKPath::asHtsPath),
                crate::logging_utils::warnEnabled().then_some(tool),
            )?;
            if self.retries < 0 {
                return Err(bad_record("java.lang.IllegalArgumentException: maxRetries must be >= 0"));
            }
            if crate::logging_utils::debugEnabled() && self.parsed.get("QUIET") != Some("true") {
                crate::command_line_program_native::logStartupConfigFields();
            }
            run(self, temp.as_deref())
        })
    }
}

/// Explicit retry counts override the current command's configuration.
pub(crate) fn bindReadRetries(args: &ParsedArguments<'_>) -> HtsResult<i32> {
    Ok(configuredReadRetries(args, sam::ReadToolOptions::parse_cloud(args)?))
}

fn configuredReadRetries(args: &ParsedArguments<'_>, retries: i32) -> i32 {
    if args.has("gcs-max-retries") {
        retries
    } else {
        crate::config_factory_native::getGATKConfig().map_or(retries, |cfg| cfg.gcsMaxRetries())
    }
}

/// These commands share Barclay's log level, read policy and path order.
/// Constructing a URI can fail here even if opening the input will fail later.
pub(crate) fn bindReadPaths<'a, T>(
    args: &'a ParsedArguments<'_>,
    bind_output: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<ReadArguments<'a, T>> {
    bindReadArguments(
        args,
        || BoundReadPaths::bindRequiredInputs(args),
        || OptionalReferenceInputArgumentCollection::new(scalarGATKPath(args, "reference")),
        bind_output,
        Ok,
    )
}

/// Reference walkers take optional reads and a required reference. Their
/// String output needs no path conversion and line width follows the
/// ambiguity fraction in the descriptor order.
pub(crate) fn bindOptionalReadPaths<'a, T>(
    args: &'a ParsedArguments<'_>,
    bind_width: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<ReadArguments<'a, T, Option<crate::gatk_path::GATKPath<'a>>>> {
    bindReadArguments(
        args,
        || BoundReadPaths::bindOptionalInputs(args),
        || crate::gatk_path::GATKPath::fromArguments(args, "reference"),
        || Ok(()),
        |()| bind_width(),
    )
}

/// Barclay visits descriptors in the same order regardless of argv order.
/// Interleave path construction with scalar conversion here. Opening files
/// and resolving intervals against a dictionary belong to startup.
fn bindReadArguments<'a, T, U, Ref>(
    args: &'a ParsedArguments<'_>,
    bind_inputs: impl FnOnce() -> HtsResult<Vec<HtsPath>>,
    bind_reference: impl FnOnce() -> HtsResult<Ref>,
    bind_output: impl FnOnce() -> HtsResult<T>,
    after_fraction: impl FnOnce(T) -> HtsResult<U>,
) -> HtsResult<ReadArguments<'a, U, Ref>> {
    use crate::read_filter_argument_definitions as rf;
    use sam::ReadToolOptions;
    let field = |name: &str| library::bind_filter_scalar(args, name);
    let collection = |name: &str| library::bind_filter_collection(args, name);
    let _ = field(rf::MIN_FRAGMENT_LENGTH_NAME)?;
    let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
    let _ = field(rf::MIN_READ_LENGTH_ARG_NAME)?;
    let policy = crate::read_input_argument_collection::bindReadValidationStringency(args)?;
    let _ = field(rf::MAX_FRAGMENT_LENGTH_NAME)?;
    ReadToolOptions::validate_shard_limit(args)?;
    let intervals = ReadIntervalOptions::bind_set(args)?;
    let sources = bind_inputs()?;
    let seconds = ReadToolOptions::parse_seconds(args)?;
    let _ = field(rf::READ_FILTER_TAG_COMP)?;
    let intervals = intervals.bind_merge(args)?;
    let reference = bind_reference()?;
    ReadToolOptions::parse_index_prefetch(args)?;
    let _ = field(rf::MATE_TOO_DISTANT_LENGTH)?;
    let _ = field(rf::AMBIGUOUS_FILTER_BASES_NAME)?;
    let retries = configuredReadRetries(args, ReadToolOptions::parse_retries(args)?);
    let _ = field(rf::MAXIMUM_END_CLIPPED_BASES)?;
    collection(rf::LIBRARY_NAME)?;
    let _ = field(rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD)?;
    let max = field(rf::MAXIMUM_MAPPING_QUALITY_NAME)?.unwrap_or(i32::MAX);
    collection(rf::PL_FILTER_NAME_LONG_NAME)?;
    let _ = field(rf::SOFT_CLIPPED_RATIO_THRESHOLD)?;
    ReadToolOptions::parse_prefetch(args)?;
    let master = crate::gatk_path::GATKPath::fromArguments(args, "sequence-dictionary")?;
    let intervals = intervals.bind_exclusion(args)?.bind_padding(args)?;
    let output = bind_output()?;
    let _ = field(rf::AMBIGUOUS_FILTER_FRACTION_NAME)?;
    collection(rf::KEEP_INTERVAL_NAME)?;
    collection(rf::READ_FILTER_EXPRESSION_LONG_NAME)?;
    collection(rf::READ_NAME_LONG_NAME)?;
    let output = after_fraction(output)?;
    let _ = field("read-filter-max-hmer")?;
    let _ = field(rf::MAX_READ_LENGTH_ARG_NAME)?;
    let temp = crate::gatk_path::GATKPath::fromArguments(args, "tmp-dir")?;
    let _ = field(rf::FILTER_TOO_SHORT_NAME)?;
    collection(rf::READ_GROUP_BLACK_LIST_LONG_NAME)?;
    let _ = field(rf::READ_FILTER_TAG_OP)?;
    let min = field(rf::MINIMUM_MAPPING_QUALITY_NAME)?.unwrap_or(10);
    collection(rf::SAMPLE_NAME)?;
    collection(rf::BLACK_LISTED_LANES_LONG_NAME)?;
    let reads = BoundReadPaths::bindRemaining(args, sources)?;
    Ok(ReadArguments {
        parsed: args, reads, reference, master, output, verbosity, policy, temp, seconds, retries,
        intervals, mapping: (min, max),
    })
}

// GATKTool.onStartup followed by ReadWalker.setReadTraversalBounds.
// Bound callers have converted the scalar options before opening files.
// Resolving the interval operands still requires an open dictionary.
fn openReadTraversal<'a>(
    args: &'a ParsedArguments<'_>,
    reference: Option<&str>,
    bound: Option<TraversalPaths<'a>>,
) -> HtsResult<(ReadsPathDataSource<'a>, Vec<QueryInterval>, bool)> {
    openReadTraversalForCounts(args, reference, bound, false)
}

fn openReadTraversalForCounts<'a>(
    args: &'a ParsedArguments<'_>,
    reference: Option<&str>,
    bound: Option<TraversalPaths<'a>>,
    local_regions: bool,
) -> HtsResult<(ReadsPathDataSource<'a>, Vec<QueryInterval>, bool)> {
    let unbound;
    let (reads, reference, master, seconds, intervals) = match bound {
        Some(paths) => (
            Some(paths.reads), paths.reference, paths.master, Some(paths.seconds), Some(paths.intervals),
        ),
        None => {
            unbound = OptionalReferenceInputArgumentCollection::new(reference)?;
            (None, &unbound, None, None, None)
        }
    };
    let master = master.as_ref().map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
    let path = reference.getReferencePath()?;
    let open = || match reads {
        Some(paths) => ReadsPathDataSource::openBoundWithRegions(args, path, false, paths, local_regions),
        None => ReadsPathDataSource::new(args, path),
    };
    // getBestAvailableSequenceDictionary prefers the master, then the
    // reference, then the reads, even with validation disabled.
    use crate::gatk_tool_native::{initialize_reference, sequences, with_reference_dictionary};
    use crate::sequence_dictionary_utils::{
        validateAndClassifyDictionaries, SequenceDictionaryCompatibility::IDENTICAL,
    };
    let bounds = |source: &ReadsPathDataSource<'_>, dict: &SAMSequenceDictionary| {
        let options = match intervals {
            Some(options) => options,
            None => ReadIntervalOptions::bind(args)?,
        };
        boundReadTraversal(args, dict, options, source.singleSource().is_none())
    };
    let (mut source, regions, unmapped, reference) = if let Some(path) = path.filter(|_| {
        master.is_none() && (!args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty())
    }) {
        with_reference_dictionary(path, |dict| {
            let reference = sequences(dict)?;
            let source = open()?;
            let (regions, unmapped) = bounds(&source, dict)?;
            Ok((source, regions, unmapped, Some(reference)))
        })?
    } else {
        let reference = path.map(initialize_reference).transpose()?;
        let source = open()?;
        let dict = master.as_ref().unwrap_or_else(|| source.getHeader().getSequenceDictionary());
        let (regions, unmapped) = bounds(&source, dict)?;
        (source, regions, unmapped, reference)
    };
    if let Some(master) = master {
        // The validation order and input remapping are the same as for
        // other GATKTool readers. Reuse the names extracted for validation.
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let headers = crate::gatk_tool_native::InputHeaders::for_reads(
                Some(&master), reference, source.getHeader().getSequenceDictionary(), source.has_cram,
            )?;
            headers.validate_sequence_dictionaries(None, &[])?;
            if !regions.is_empty() && headers.master != headers.reads {
                source.interval_reference = headers.master;
            }
        } else if !regions.is_empty() {
            source.interval_reference = Some(sequences(&master)?);
        }
    } else if let Some(reference) = reference {
        let same_indices = if args.get("disable-sequence-dictionary-validation") == Some("true") {
            false
        } else {
            let reads = source
                .getHeader()
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .map(|s| {
                    (
                        s.getSequenceName().unwrap_or_default().to_owned(),
                        s.getSequenceLength(),
                    )
                })
                .collect::<Vec<_>>();
            validateAndClassifyDictionaries(
                "reference",
                &reference,
                "reads",
                &reads,
                source.has_cram,
                false,
            )? == IDENTICAL
        };
        if !same_indices && !regions.is_empty() {
            source.interval_reference = Some(reference);
        }
    }
    if let Some(seconds) = seconds {
        crate::progress_meter::ProgressMeter::validateSeconds(seconds)?;
    }
    source.setTraversalBounds(&regions, unmapped)?;
    Ok((source, regions, unmapped))
}

/// ProgressMeter samples a locus only every thousand accepted records.
/// Keep the short tail local so a writer may take ownership of each record
/// without copying the record or retaining a reference to its header.
struct ReadProgress {
    meter: ProgressMeter<'static>,
    pending: i64,
}

impl ReadProgress {
    fn start(seconds: f64) -> HtsResult<Self> {
        let mut meter = ProgressMeter::new(seconds)?;
        meter.setRecordLabel("reads")?;
        meter.start()?;
        Ok(Self { meter, pending: 0 })
    }

    #[inline]
    fn timeToCheck(&mut self) -> bool {
        self.pending += 1;
        self.pending == ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS
    }

    fn update(&mut self, locus: Option<(String, i32)>) -> HtsResult<()> {
        self.meter.update_by(|| Ok(locus), self.pending)?;
        self.pending = 0;
        Ok(())
    }

    #[inline]
    fn apply<R: std::borrow::Borrow<SAMRecord>>(&mut self, record: R, apply: impl FnOnce(R) -> HtsResult<()>) -> HtsResult<()> {
        if !self.timeToCheck() {
            return apply(record);
        }
        let read = record.borrow();
        let locus = if mapped(read) && SimpleInterval::isValid(
            Some(read.getReferenceName()), read.getAlignmentStart(), read.getAlignmentEnd().map_err(alignment_end_failure)?,
        ) {
            Some((read.getReferenceName().to_owned(), read.getAlignmentStart()))
        } else {
            None
        };
        apply(record)?;
        self.update(locus)
    }

    fn stop(mut self) -> HtsResult<()> {
        if self.pending != 0 {
            self.meter.update_by(|| Ok(None), self.pending)?;
        }
        self.meter.stop()
    }
}

fn run<'a, T: Default, R: Display>(
    args: &'a ParsedArguments<'_>,
    bound: TraversalPaths<'a>,
    mut filters: Vec<Predicate<'_>>,
    apply: impl Fn(&mut T, &SAMRecord) -> HtsResult<()> + Copy,
    applyLength: Option<fn(&mut T, i32)>,
    output: &OptionalTextOutputArgumentCollection<'_>,
    onTraversalSuccess: impl Fn(T, &OptionalTextOutputArgumentCollection<'_>, bool) -> HtsResult<R>,
) -> HtsResult<()> {
    let info = crate::command_line_program_native::infoEnabled();
    let seconds = bound.seconds;
    let (mut source, regions, unmapped) = openReadTraversalForCounts(args, None, Some(bound), applyLength.is_some())?;
    filter_options::native::checkResolvedInstances(args)?;
    let mut count = T::default();
    let mut progress = info.then(|| ReadProgress::start(seconds)).transpose()?;
    let lengths = applyLength.filter(|_| regions.is_empty() && !unmapped);
    let quiet = if let Some(add) = lengths.filter(|_| !info) {
        source.tryTraverseQuietLengths(&mut filters, &mut count, add, apply)?
    } else {
        None
    };
    let scanned = if quiet.is_some() {
        quiet
    } else if let Some(add) = lengths {
        source.tryTraverseReadLengths(&mut filters, |row, dict| match row {
            ReadLengthProjection::Full(read) => match &mut progress {
                Some(meter) => meter.apply(read, |read| apply(&mut count, read)),
                None => apply(&mut count, read),
            },
            ReadLengthProjection::SingleMatch { reference_index, start, length, .. } => {
                add(&mut count, *length);
                if let Some(meter) = &mut progress {
                    if meter.timeToCheck() {
                        // The compact row already checked its full span and
                        // reference. Resolve the name only at a meter tick.
                        let locus = dict.getSequenceByIndex(*reference_index)
                            .and_then(|s| s.getSequenceName())
                            .map(|name| (name.to_owned(), *start));
                        meter.update(locus)?;
                    }
                }
                Ok(())
            }
        })?
    } else {
        None
    };
    if let Some(mut progress) = progress {
        let total = match scanned {
            Some(total) => total,
            None => source.traverse_owned(
                &regions, unmapped, &mut filters, &mut (&mut count, &mut progress),
                |(state, meter), read| meter.apply(&read, |read| apply(state, read)),
            )?,
        };
        Predicate::report(&filters, total);
        progress.stop()?;
    } else if scanned.is_none() {
        source.traverse(&regions, unmapped, &mut filters, &mut count, apply)?;
    }
    let result = onTraversalSuccess(count, output, info)?;
    println!("Tool returned:\n{result}");
    Ok(())
}

fn execute(tool: &str, args: &[String]) -> HtsResult<()> {
    process_counter(tool, args, None)
}

pub(crate) fn validate_counter(tool: &str, args: &[String]) -> HtsResult<bool> {
    let mut valid = false;
    process_counter(tool, args, Some(&mut valid))?;
    Ok(valid)
}

fn process_counter(tool: &str, args: &[String], validation: Option<&mut bool>) -> HtsResult<()> {
    use crate::main_program::ToolUsage;
    let usage = match tool {
        "CountReads" => ToolUsage::CountReads,
        "CountBases" => ToolUsage::CountBases,
        "FlagStat" => ToolUsage::FlagStat,
        _ => return Err(unsupported(tool)),
    };
    let _config = crate::config_factory_native::initializeReadConfigurations(args)?;
    let mut specs = ARGS.to_vec();
    // Barclay resolves read-filter names before checking for a missing
    // input. Keep the selected filters so usage can omit inactive groups.
    specs[0].required = false;
    specs.push(SEQUENCE_DICTIONARY);
    specs.push(Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false));
    sam::ReadToolOptions::extend_inherited(&mut specs);
    specs.extend_from_slice(sam::ReadToolOptions::WRITER_ARGUMENTS);
    // Preserve explicit help operands across argument-file expansion.
    specs.push(Spec::new("help", "h", true, true));
    // Only these walkers bind output as a GATKPath. Spark counters reuse
    // ARGS but have an untagged String output and literal path handling.
    for spec in &mut specs {
        sam::ReadToolOptions::preserve_flag_alias(spec);
        if matches!(spec.name, "output" | "reference" | "input" | "read-index" | "tmp-dir") {
            spec.taggable = true;
        }
    }
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    if let Some(names) = crate::config_factory_native::restrictedReadFilters() {
        specs.retain(|arg| filter_options::native::isAvailable(&names, arg.name));
    }
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(args)
        .map_err(|e| {
            if validation.is_none() { usage.print_parse_error_usage(); }
            Failure(1, e.to_string())
        })?;
    if usage.handle_special_arguments(&parsed)? {
        return Ok(());
    }
    let arguments = bindReadPaths(&parsed, || OptionalTextOutputArgumentCollection::fromArguments(&parsed))
        .inspect_err(|_| { if validation.is_none() { usage.print_parse_error_usage(); } })?;
    let bind = || {
        let resolved = sam::ResolvedReadFilters::from_bound(
            &parsed, &["WellformedReadFilter"], arguments.mapping,
        )?;
        if arguments.reads.sources.is_empty() {
            return Err(Failure(1, "Argument input was missing: Argument 'input' is required".into()));
        }
        library::check_header_arguments(&parsed)?;
        resolved.predicates(&parsed)
    };
    let filters = bind()
        .inspect_err(|e| { if validation.is_none() { sam::ReadToolOptions::binding_error(&parsed, usage, e); } })?;
    if let Some(valid) = validation {
        *valid = true;
        return Ok(());
    }
    arguments.start(tool, |ReadArguments { reads, reference, master, output, seconds, intervals, .. }, _| {
        let bound = TraversalPaths { reads, reference: &reference, master, seconds, intervals };
        // Errors after binding retain only the active read-filter arguments.
        let result = match usage {
            ToolUsage::CountReads => run(
                &parsed, bound, filters,
                crate::count_reads_native::apply,
                Some(|count, _| crate::count_reads_native::count_read(count)),
                &output,
                crate::count_reads_native::onTraversalSuccess,
            ),
            ToolUsage::CountBases => run(
                &parsed, bound, filters,
                crate::count_bases_native::apply,
                Some(crate::count_bases_native::apply_length),
                &output,
                crate::count_bases_native::onTraversalSuccess,
            ),
            ToolUsage::FlagStat => run(
                &parsed, bound, filters,
                crate::flag_stat_native::apply,
                None,
                &output,
                crate::flag_stat_native::onTraversalSuccess,
            ),
            _ => unreachable!(),
        };
        result.inspect_err(|e| usage.print_read_interval_error_usage(&parsed, e))
    })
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
