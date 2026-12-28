//! CollectReadCounts.java — local merged-read traversal, HDF5 and TSV output.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateIntervalArgumentCollection, validateOutputFiles,
    },
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    read_walker_native::{
        library, mapped, sam::{resolveReadFilters, ResolvedReadFilters}, Predicate, ReadsPathDataSource,
    },
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    sequence_dictionary_utils::validateDictionaries,
    simple_count::SimpleCount,
    simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval,
    simple_locatable_metadata::SimpleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMRecord, SAMSequenceDictionary},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const DEFAULT_MINIMUM_MAPPING_QUALITY: i32 = 30;
pub const FORMAT_LONG_NAME: &str = "format";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new(FORMAT_LONG_NAME, "", false, false),
    RequiredIntervalArgumentCollection::INTERVALS,
    Spec::new("input", "I", false, true).required().taggable(),
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("read-index", "read-index", false, true).taggable(),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("read-filter", "RF", false, true),
    Spec::new("inverted-read-filter", "XRF", false, true),
    Spec::new("disable-read-filter", "DF", false, true),
    Spec::new("disable-tool-default-read-filters", "", true, false),
    Spec::new("minimum-mapping-quality", "", false, false),
    Spec::new("maximum-mapping-quality", "", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn runtime(err: impl ToString) -> Failure {
    Failure(3, err.to_string())
}

// CollectAllelicCounts inherits a second MappedReadFilter from LocusWalker.
// The descriptor retains one filter for each name, in first-seen order.
pub(crate) fn resolveDefaultReadFilters(
    args: &ParsedArguments<'_>, required: &[&str],
) -> HtsResult<ResolvedReadFilters> {
    const DEFAULTS: &[&str] = &[
        "WellformedReadFilter",
        "MappedReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "MappingQualityReadFilter",
    ];
    let (filters, ()) = resolveReadFilters(args, DEFAULTS, DEFAULT_MINIMUM_MAPPING_QUALITY, None, || {
        // GATKTool and GATKSparkTool declare their inherited fields in
        // different orders. A null scalar was present, an empty list was not.
        for &name in required {
            if args.get(name).is_none() {
                return Err(Failure(1, format!(
                    "Argument {name} was missing: Argument '{name}' is required"
                )));
            }
        }
        Ok(())
    })?;
    Ok(filters)
}

pub(crate) fn getDefaultReadFilters<'a>(
    args: &'a ParsedArguments<'_>,
) -> HtsResult<Vec<Predicate<'a>>> {
    resolveDefaultReadFilters(args, &["output", "intervals", "input"])?.predicates(args)
}

// The File scalar satisfies Barclay's presence check even when cleared.
// Validate at the original validateOutputFiles call, before any output.
pub(crate) fn countOutput<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<&'a Path> {
    match args.get("output") {
        None => Err(Failure(1, "Argument output was missing: Argument 'output' is required".into())),
        Some("null") => Err(illegalArgument("Null object is not allowed here.")),
        Some(output) => Ok(Path::new(output)),
    }
}

/// The detector is scoped to the current contig. The input ranges are already
/// dictionary-sorted and nonoverlapping, so a point query has at most one hit.
struct CachedOverlapDetector {
    first: usize,
    limit: usize,
    cachedResult: usize,
}

impl CachedOverlapDetector {
    fn new(intervals: &[SimpleInterval], contig: &str) -> HtsResult<Self> {
        let first = intervals
            .iter()
            .position(|v| v.getContig() == contig)
            .ok_or_else(|| {
                illegalArgument("The collection is empty: collection must not be null or empty.")
            })?;
        let limit = first
            + intervals[first..]
                .iter()
                .take_while(|v| v.getContig() == contig)
                .count();
        if intervals[first..limit]
            .windows(2)
            .any(|p| p[0].getEnd() >= p[1].getStart())
        {
            return Err(illegalArgument("Input intervals may not be overlapping."));
        }
        Ok(Self {
            first,
            limit,
            cachedResult: first,
        })
    }

    fn getOverlap(&mut self, intervals: &[SimpleInterval], pos: i32) -> Option<usize> {
        let cached = &intervals[self.cachedResult];
        if cached.getStart() <= pos && pos <= cached.getEnd() {
            return Some(self.cachedResult);
        }
        let i =
            self.first + intervals[self.first..self.limit].partition_point(|v| v.getEnd() < pos);
        if i == self.limit || intervals[i].getStart() > pos {
            return None;
        }
        self.cachedResult = i;
        Some(i)
    }
}

struct CollectReadCounts {
    intervals: Vec<SimpleInterval>,
    intervalMultiset: Vec<i32>,
    intervalCachedOverlapDetector: Option<CachedOverlapDetector>,
}

impl CollectReadCounts {
    fn onTraversalStart(intervals: Vec<SimpleInterval>) -> Self {
        Self {
            intervalMultiset: vec![0; intervals.len()],
            intervals,
            intervalCachedOverlapDetector: None,
        }
    }

    fn apply(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if !mapped(read) {
            return Err(runtime("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getContig()\" is null"));
        }
        let contig = read.getReferenceName();
        if !self
            .intervalCachedOverlapDetector
            .as_ref()
            .is_some_and(|d| self.intervals[d.first].getContig() == contig)
        {
            self.intervalCachedOverlapDetector =
                Some(CachedOverlapDetector::new(&self.intervals, contig)?);
        }
        let detector = self
            .intervalCachedOverlapDetector
            .as_mut()
            .expect("current contig detector");
        // Traversal queries return overlapping reads. Only a read's alignment
        // START contributes to its bin, irrespective of its end or mate.
        if let Some(bin) = detector.getOverlap(&self.intervals, read.getAlignmentStart()) {
            self.intervalMultiset[bin] = self.intervalMultiset[bin]
                .checked_add(1)
                .ok_or_else(|| illegalArgument("too many occurrences"))?;
        }
        Ok(())
    }

    fn onTraversalSuccess(
        self,
        sample: SimpleSampleMetadata,
        dictionary: SAMSequenceDictionary,
        output: &Path,
        hdf5: bool,
    ) -> HtsResult<()> {
        let records = self
            .intervals
            .into_iter()
            .zip(self.intervalMultiset)
            .map(|(v, count)| SimpleCount::new(Some(v), count))
            .collect::<HtsResult<Vec<_>>>()?;
        let metadata = SimpleLocatableMetadata::new(dictionary);
        let counts = SimpleCountCollection::new(sample, metadata, records)?;
        if hdf5 {
            counts.writeHDF5(output)
        } else {
            counts.write(output)
        }
    }
}

fn run(args: &ParsedArguments) -> HtsResult<()> {
    let hdf5 = match args.get(FORMAT_LONG_NAME).unwrap_or("HDF5") {
        "TSV" | "null" => false,
        "HDF5" => true,
        value => return Err(Failure(1, format!(
            "Argument format has a bad value: {value}. '{value}' is not a valid value for Format. Allowed values are Possible values: {{TSV, HDF5}} "
        ))),
    };
    let mut filters = getDefaultReadFilters(args)?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    let spec = args
        .get("reference")
        .filter(|v| *v != "null" || args.tags("reference").first().is_some_and(Option::is_some))
        .map(HtsPath::new)
        .transpose()
        .map_err(user)?;
    let path = spec
        .as_ref()
        .map(|s| s.toPath().map_err(user))
        .transpose()?;
    let reference = path.map(ReferenceContext::new).transpose()?;
    let mut source = ReadsPathDataSource::new(args, path)?;
    if args.get("read-validation-stringency") == Some("STRICT") {
        source.prepare_packed_bam_queries();
    }
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = match reference.as_ref() {
        Some(r) => r.getSequenceDictionary()?,
        None => dict,
    };
    let intervals = RequiredIntervalArgumentCollection::new(args).getIntervals(args, master)?;
    if reference.is_some() && args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries(
            "reference",
            &sequences(master)?,
            "reads",
            &sequences(dict)?,
            source.has_cram,
        )?;
    }
    let unmapped = args
        .values("intervals")
        .iter()
        .any(|v| v.eq_ignore_ascii_case("unmapped"));
    let mut regions = intervals
        .iter()
        .map(|v| {
            QueryInterval::new(
                dict.getSequenceIndex(v.getContig()),
                v.getStart(),
                v.getEnd(),
            )
            .map_err(user)
        })
        .collect::<HtsResult<Vec<_>>>()?;
    let regions = QueryInterval::optimizeIntervals(&mut regions);
    source.setTraversalBounds(&regions, unmapped)?;
    validateIntervalArgumentCollection(
        args.get("interval-set-rule").unwrap_or("UNION"),
        integer(args, "interval-exclusion-padding", 0)?,
        integer(args, "interval-padding", 0)?,
        args.get("interval-merging-rule").unwrap_or("ALL"),
    )?;
    let output = countOutput(args)?;
    validateOutputFiles(&[output])?;
    let sample = SimpleSampleMetadata::fromHeader(header)?;
    let mut tool = CollectReadCounts::onTraversalStart(intervals);
    source.traverse(
        &regions,
        unmapped,
        &mut filters,
        &mut tool,
        CollectReadCounts::apply,
    )?;
    if let Some(r) = reference {
        r.close()?;
    }
    tool.onTraversalSuccess(
        sample,
        source.getHeader().getSequenceDictionary().clone(),
        output,
        hdf5,
    )
}

// The parser normally checks required fields before the caller can resolve
// plugins. Keep its binding-time error for null collection operands, including
// those in response files. A tagged path called "null" remains a real input.
pub(crate) fn runWithReadFilters(
    args: &[impl AsRef<OsStr>],
    mut specs: Vec<Spec<'static>>,
    run: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut bindCollections = false;
    let mut raw = Vec::with_capacity(args.len());
    for arg in args {
        let value = arg.as_ref().to_str().ok_or("Invalid UTF-8 argument")?;
        bindCollections |= matches!(value, "null" | "-arguments_file" | "--arguments_file");
        raw.push(value.to_owned());
    }
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    for spec in &mut specs {
        if matches!(spec.name, "input" | "intervals" | "output" | "reference") {
            spec.required &= spec.collection && bindCollections;
        }
    }
    match CommandLineArgumentParser::new(&specs).parseArguments(&raw) {
        Ok(parsed) => return run(&parsed),
        Err(e) if bindCollections && e.class_name.ends_with("$MissingArgument") => {}
        Err(e) => return Err(Failure(1, e.message)),
    }
    // Only an absent or empty required collection can reach this path.
    // An explicit null in a required collection has already failed above.
    for spec in &mut specs {
        if matches!(spec.name, "input" | "intervals") {
            spec.required = false;
        }
    }
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    run(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(runWithReadFilters(args, FIELDS.to_vec(), run))
}
