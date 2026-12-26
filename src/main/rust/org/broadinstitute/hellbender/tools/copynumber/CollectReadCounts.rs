//! CollectReadCounts.java — local merged-read traversal, HDF5 and TSV output.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateIntervalArgumentCollection, validateOutputFiles,
    },
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    read_walker_native::{library, mapped, Filter, Predicate, ReadsPathDataSource},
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

pub(crate) fn getDefaultReadFilters<'a>(
    args: &'a ParsedArguments<'_>,
) -> HtsResult<Vec<Predicate<'a>>> {
    library::validate(args, true)?;
    let minimum = integer(
        args,
        "minimum-mapping-quality",
        DEFAULT_MINIMUM_MAPPING_QUALITY,
    )?;
    let maximum = integer(args, "maximum-mapping-quality", i32::MAX)?;
    let defaults = [
        "WellformedReadFilter",
        "MappedReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "MappingQualityReadFilter",
    ];
    // GATKReadFilterPluginDescriptor.validateAndResolvePlugins, scoped to
    // this tool's defaults. Re-enabling a default should not apply it twice.
    let disabled = args.values("disable-read-filter");
    let requested = args.values("read-filter");
    let inverted = args.values("inverted-read-filter");
    let no_defaults = args.get("disable-tool-default-read-filters") == Some("true");
    let is_default = |name: &str| defaults.contains(&name);
    for (names, action) in [(requested, "enabled"), (disabled, "disabled")] {
        for (i, name) in names.iter().enumerate() {
            if names[..i].contains(name) {
                return Err(Failure(1, format!("Illegal argument value: The read filter(s) are {action} more than once: {name}")));
            }
        }
    }
    if let Some(name) = requested
        .iter()
        .chain(inverted)
        .find(|n| disabled.contains(n))
    {
        return Err(Failure(
            1,
            format!("The read filter(s): {name} are both enabled and disabled"),
        ));
    }
    if requested.iter().any(|n| inverted.contains(n)) {
        // The original prints the previously computed, empty disabled intersection.
        return Err(Failure(
            1,
            "The read filter(s):  are both enabled and inverted".into(),
        ));
    }
    for name in disabled.iter().filter(|n| !is_default(n)) {
        Filter::parse(name, args, minimum, maximum)?;
        eprintln!("WARN  GATKReadFilterPluginDescriptor - Disabled filter ({name}) is not enabled by this tool");
    }
    for name in requested.iter().filter(|n| is_default(n)) {
        eprintln!("WARN  GATKReadFilterPluginDescriptor - Redundant enabled filter ({name}) is enabled for this tool by default");
    }
    if !no_defaults {
        if let Some(name) = inverted.iter().find(|n| is_default(n)) {
            return Err(Failure(1, format!("The read filter(s): [{name}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter")));
        }
    }
    if disabled.iter().any(|n| n == "MappingQualityReadFilter") {
        eprintln!("WARN  GATKReadFilterPluginDescriptor - Values were supplied for (MappingQualityReadFilter) that is also disabled");
    }
    let mut filters = Vec::new();
    for name in defaults {
        if !no_defaults && !disabled.iter().any(|n| n == name) {
            filters.push(Predicate::new(
                name,
                Filter::parse(name, args, minimum, maximum)?,
                false,
            ));
        }
    }
    for name in requested {
        if no_defaults || !is_default(name) {
            filters.push(Predicate::new(
                name,
                Filter::parse(name, args, minimum, maximum)?,
                false,
            ));
        }
    }
    for name in inverted {
        filters.push(Predicate::new(
            name,
            Filter::parse(name, args, minimum, maximum)?,
            true,
        ));
    }
    Ok(filters)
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
        "TSV" => false,
        "HDF5" => true,
        value => return Err(Failure(1, format!(
            "Argument format has a bad value: {value}. '{value}' is not a valid value for Format. Allowed values are Possible values: {{TSV, HDF5}} "
        ))),
    };
    let output = Path::new(
        args.get("output")
            .ok_or("Argument output was missing: Argument 'output' is required")?,
    );
    let mut filters = getDefaultReadFilters(args)?;
    let spec = args
        .get("reference")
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

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut specs = FIELDS.to_vec();
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    run(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
