//! FilterIntervals.java. Supports local SAM-prefixed annotation and read-count
//! tables. Intersections require equal coordinates, not merely an overlap.
#![allow(non_snake_case)]
use crate::{
    annotated_interval::AnnotatedInterval,
    annotated_interval_collection::AnnotatedIntervalCollection,
    annotation_key::AnnotationKey,
    annotation_map::AnnotationValue,
    copy_number_annotations::{GC_CONTENT, MAPPABILITY, SEGMENTAL_DUPLICATION_CONTENT},
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateIntervalArgumentCollection, validateOutputFiles,
    },
    copy_number_standard_argument::ANNOTATED_INTERVALS_FILE_LONG_NAME,
    failure::{Failure, HtsResult},
    locatable_metadata::LocatableMetadata,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    variant_walker::native::{report, user},
};
use commons_math::inference::Percentile;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    collections::{HashMap, HashSet},
    ffi::OsStr,
    path::Path,
    process::ExitCode,
};

pub const MINIMUM_GC_CONTENT_LONG_NAME: &str = "minimum-gc-content";
pub const MAXIMUM_GC_CONTENT_LONG_NAME: &str = "maximum-gc-content";
pub const MINIMUM_MAPPABILITY_LONG_NAME: &str = "minimum-mappability";
pub const MAXIMUM_MAPPABILITY_LONG_NAME: &str = "maximum-mappability";
pub const MINIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME: &str =
    "minimum-segmental-duplication-content";
pub const MAXIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME: &str =
    "maximum-segmental-duplication-content";
pub const LOW_COUNT_FILTER_COUNT_THRESHOLD_LONG_NAME: &str = "low-count-filter-count-threshold";
pub const LOW_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME: &str =
    "low-count-filter-percentage-of-samples";
pub const EXTREME_COUNT_FILTER_MINIMUM_PERCENTILE_LONG_NAME: &str =
    "extreme-count-filter-minimum-percentile";
pub const EXTREME_COUNT_FILTER_MAXIMUM_PERCENTILE_LONG_NAME: &str =
    "extreme-count-filter-maximum-percentile";
pub const EXTREME_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME: &str =
    "extreme-count-filter-percentage-of-samples";

const fn number(name: &'static str) -> Spec<'static> {
    Spec::new(name, "", false, false)
}

const FIELDS: &[Spec<'static>] = &[
    Spec::new(ANNOTATED_INTERVALS_FILE_LONG_NAME, "", false, false),
    Spec::new("input", "I", false, true),
    Spec::new("output", "O", false, false).required(),
    RequiredIntervalArgumentCollection::INTERVALS,
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
    number(MINIMUM_GC_CONTENT_LONG_NAME),
    number(MAXIMUM_GC_CONTENT_LONG_NAME),
    number(MINIMUM_MAPPABILITY_LONG_NAME),
    number(MAXIMUM_MAPPABILITY_LONG_NAME),
    number(MINIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME),
    number(MAXIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME),
    number(LOW_COUNT_FILTER_COUNT_THRESHOLD_LONG_NAME),
    number(LOW_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME),
    number(EXTREME_COUNT_FILTER_MINIMUM_PERCENTILE_LONG_NAME),
    number(EXTREME_COUNT_FILTER_MAXIMUM_PERCENTILE_LONG_NAME),
    number(EXTREME_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME),
];

fn bounded(args: &ParsedArguments, name: &str, default: f64, max: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    let value = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))?;
    // Barclay tests the two bounds independently. NaN passes both checks
    // but fails the inclusive annotation filter in updateMaskByAnnotationFilter.
    if value < 0.0 || value > max {
        return Err(Failure(
            1,
            format!(
                "Argument {name} has a bad value: {}. allowed range [0.0, {}].",
                double::toString(value),
                double::toString(max)
            ),
        ));
    }
    Ok(value)
}

struct FilterIntervals<'a> {
    inputAnnotatedIntervalsFile: Option<&'a Path>,
    inputReadCountFiles: Vec<&'a Path>,
    outputFilteredIntervalsFile: &'a Path,
    annotationFilters: [(AnnotationKey, f64, f64); 3],
    lowCountFilterCountThreshold: i32,
    lowCountFilterPercentageOfSamples: f64,
    extremeCountFilterMinimumPercentile: f64,
    extremeCountFilterMaximumPercentile: f64,
    extremeCountFilterPercentageOfSamples: f64,
}

impl<'a> FilterIntervals<'a> {
    fn new(args: &'a ParsedArguments) -> HtsResult<Self> {
        let fraction = |name, default| bounded(args, name, default, 1.0);
        let percent = |name, default| bounded(args, name, default, 100.0);
        let annotationFilters = [
            (
                GC_CONTENT,
                fraction(MINIMUM_GC_CONTENT_LONG_NAME, 0.1)?,
                fraction(MAXIMUM_GC_CONTENT_LONG_NAME, 0.9)?,
            ),
            (
                MAPPABILITY,
                fraction(MINIMUM_MAPPABILITY_LONG_NAME, 0.9)?,
                fraction(MAXIMUM_MAPPABILITY_LONG_NAME, 1.0)?,
            ),
            (
                SEGMENTAL_DUPLICATION_CONTENT,
                fraction(MINIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME, 0.0)?,
                fraction(MAXIMUM_SEGMENTAL_DUPLICATION_CONTENT_LONG_NAME, 0.5)?,
            ),
        ];
        let threshold = integer(args, LOW_COUNT_FILTER_COUNT_THRESHOLD_LONG_NAME, 10)?;
        if threshold < 0 {
            return Err(Failure(1, format!(
                "Argument {LOW_COUNT_FILTER_COUNT_THRESHOLD_LONG_NAME} has a bad value: {threshold}. minimum allowed value 0"
            )));
        }
        Ok(Self {
            inputAnnotatedIntervalsFile: args
                .get(ANNOTATED_INTERVALS_FILE_LONG_NAME)
                .map(Path::new),
            inputReadCountFiles: args.values("input").iter().map(Path::new).collect(),
            outputFilteredIntervalsFile: Path::new(
                args.get("output")
                    .ok_or("Argument output was missing: Argument 'output' is required")?,
            ),
            annotationFilters,
            lowCountFilterCountThreshold: threshold,
            lowCountFilterPercentageOfSamples: percent(
                LOW_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME,
                50.0,
            )?,
            extremeCountFilterMinimumPercentile: percent(
                EXTREME_COUNT_FILTER_MINIMUM_PERCENTILE_LONG_NAME,
                1.0,
            )?,
            extremeCountFilterMaximumPercentile: percent(
                EXTREME_COUNT_FILTER_MAXIMUM_PERCENTILE_LONG_NAME,
                99.0,
            )?,
            extremeCountFilterPercentageOfSamples: percent(
                EXTREME_COUNT_FILTER_PERCENTAGE_OF_SAMPLES_LONG_NAME,
                90.0,
            )?,
        })
    }

    fn validateArguments(&self, args: &ParsedArguments) -> HtsResult<()> {
        validateIntervalArgumentCollection(
            args.get("interval-set-rule").unwrap_or("UNION"),
            integer(args, "interval-exclusion-padding", 0)?,
            integer(args, "interval-padding", 0)?,
            args.get("interval-merging-rule").unwrap_or("ALL"),
        )?;
        if self.inputAnnotatedIntervalsFile.is_none() && self.inputReadCountFiles.is_empty() {
            return Err(user("Must provide annotated intervals or counts."));
        }
        if self
            .inputReadCountFiles
            .iter()
            .collect::<HashSet<_>>()
            .len()
            != self.inputReadCountFiles.len()
        {
            return Err(illegalArgument(
                "List of input read-count files cannot contain duplicates.",
            ));
        }
        for path in self
            .inputAnnotatedIntervalsFile
            .into_iter()
            .chain(self.inputReadCountFiles.iter().copied())
        {
            if path.to_string_lossy().starts_with("gs://") {
                return Err(Failure(
                    69,
                    "GCS interval inputs are unavailable in the JVM-free build.".into(),
                ));
            }
            if !path.exists() {
                let abs = std::env::current_dir().map_err(user)?.join(path);
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The input file does not exist.",
                    abs.display()
                )));
            }
        }
        validateOutputFiles(&[self.outputFilteredIntervalsFile])
    }

    fn resolveAndValidateIntervals(
        &self,
        args: &ParsedArguments,
        annotations: Option<&AnnotatedIntervalCollection>,
        first: Option<&SimpleCountCollection>,
    ) -> HtsResult<SimpleIntervalCollection> {
        let metadata = annotations
            .map(AnnotatedIntervalCollection::getMetadata)
            .or_else(|| first.map(SimpleCountCollection::getMetadata))
            .ok_or_else(|| user("Must provide annotated intervals or counts."))?;
        let mut resolved = RequiredIntervalArgumentCollection::new(args)
            .getIntervals(args, metadata.getSequenceDictionary())?;
        if let Some(annotations) = annotations {
            let lookup: HashSet<_> = annotations
                .getRecords()
                .iter()
                .map(AnnotatedInterval::getInterval)
                .collect();
            resolved.retain(|v| lookup.contains(v));
        }
        if let Some(first) = first {
            let lookup: HashSet<_> = first.getIntervals().collect();
            resolved.retain(|v| lookup.contains(v));
        }
        if resolved.is_empty() {
            return Err(illegalArgument(
                "At least one interval must remain after intersection.",
            ));
        }
        SimpleIntervalCollection::new(metadata, resolved)
    }

    fn constructReadCountMatrix(
        &self,
        subset: &HashSet<&SimpleInterval>,
        first: &SimpleCountCollection,
    ) -> HtsResult<Vec<Vec<i32>>> {
        let mut rows = Vec::with_capacity(self.inputReadCountFiles.len());
        for (sample, &path) in self.inputReadCountFiles.iter().enumerate() {
            // Reuse the first sample read to intersect intervals. A row must
            // preserve the record order of its own input, including ties.
            let other;
            let collection = if sample == 0 {
                first
            } else {
                other = SimpleCountCollection::read(path)?;
                &other
            };
            let row: Vec<_> = collection
                .getRecords()
                .iter()
                .filter(|v| subset.contains(v.getInterval()))
                .map(|v| v.getCount())
                .collect();
            if row.len() != subset.len() {
                return Err(illegalArgument(format!(
                    "Intervals for read-count file {} do not contain all specified intervals.",
                    path.display()
                )));
            }
            rows.push(row);
        }
        Ok(rows)
    }

    fn filterIntervals(
        &self,
        intervals: &SimpleIntervalCollection,
        annotations: Option<&AnnotatedIntervalCollection>,
        first: Option<&SimpleCountCollection>,
    ) -> HtsResult<SimpleIntervalCollection> {
        let subset: HashSet<_> = intervals.getIntervals().iter().collect();
        let mut mask = vec![false; intervals.size()];
        if let Some(annotations) = annotations {
            let rows: Vec<_> = annotations
                .getRecords()
                .iter()
                .filter(|v| subset.contains(v.getInterval()))
                .collect();
            if !rows
                .iter()
                .map(|v| v.getInterval())
                .eq(intervals.getIntervals())
            {
                return Err(Failure(
                    3,
                    "After intersection, intervals should match those of annotated intervals."
                        .into(),
                ));
            }
            let keys = rows[0].getAnnotationMap().getKeys();
            for (key, min, max) in self.annotationFilters {
                if keys.contains(&key) {
                    updateMaskByAnnotationFilter(&rows, &mut mask, key, min, max)?;
                }
            }
        }

        if let Some(first) = first {
            let matrix = self.constructReadCountMatrix(&subset, first)?;
            let n = matrix.len() as f64;
            for (i, reject) in mask.iter_mut().enumerate() {
                if !*reject
                    && matrix
                        .iter()
                        .filter(|row| row[i] < self.lowCountFilterCountThreshold)
                        .count() as f64
                        > self.lowCountFilterPercentageOfSamples * n / 100.0
                {
                    *reject = true;
                }
            }
            let passing = countNumberPassing(&mask)?;
            let mut outliers = vec![0usize; intervals.size()];
            let mut counts = Vec::with_capacity(passing);
            for row in &matrix {
                counts.clear();
                counts.extend(
                    row.iter()
                        .zip(&mask)
                        .filter_map(|(&c, &skip)| (!skip).then_some(c)),
                );
                counts.sort_unstable();
                let threshold = |p| -> HtsResult<f64> {
                    if p == 0.0 {
                        return Ok(0.0);
                    }
                    Ok(Percentile::new(p)
                        .map_err(illegalArgument)?
                        .evaluate_sorted_counts(&counts))
                };
                let lower = threshold(self.extremeCountFilterMinimumPercentile)?;
                let upper = threshold(self.extremeCountFilterMaximumPercentile)?;
                for (total, &value) in outliers.iter_mut().zip(row) {
                    let count = f64::from(value);
                    if !(lower <= count && count <= upper) {
                        *total += 1;
                    }
                }
            }
            for (reject, failures) in mask.iter_mut().zip(outliers) {
                if failures as f64 > self.extremeCountFilterPercentageOfSamples * n / 100.0 {
                    *reject = true;
                }
            }
            countNumberPassing(&mask)?;
        }

        let mut perContig = HashMap::new();
        for (v, &reject) in intervals.getIntervals().iter().zip(&mask) {
            if !reject {
                *perContig.entry(v.getContig()).or_insert(0usize) += 1;
            }
        }
        for (v, reject) in intervals.getIntervals().iter().zip(&mut mask) {
            if !*reject && perContig[v.getContig()] == 1 {
                *reject = true;
            }
        }
        countNumberPassing(&mask)?;
        let records = intervals
            .getIntervals()
            .iter()
            .zip(mask)
            .filter_map(|(v, reject)| (!reject).then(|| v.clone()))
            .collect();
        SimpleIntervalCollection::new(intervals.getMetadata(), records)
    }

    fn doWork(&self, args: &ParsedArguments) -> HtsResult<()> {
        self.validateArguments(args)?;
        let annotations = self
            .inputAnnotatedIntervalsFile
            .map(AnnotatedIntervalCollection::fromFile)
            .transpose()?;
        let first = self
            .inputReadCountFiles
            .first()
            .map(|v| SimpleCountCollection::read(v))
            .transpose()?;
        let intervals =
            self.resolveAndValidateIntervals(args, annotations.as_ref(), first.as_ref())?;
        let filtered = self.filterIntervals(&intervals, annotations.as_ref(), first.as_ref())?;
        let mut output =
            IntervalList::withDictionary(filtered.getMetadata().getSequenceDictionary().clone());
        for v in filtered.getIntervals() {
            output
                .add(Interval::new(v.getContig(), v.getStart(), v.getEnd()))
                .map_err(illegalArgument)?;
        }
        output
            .write(self.outputFilteredIntervalsFile)
            .map_err(|e| Failure(3, format!("htsjdk.samtools.SAMException: {e}")))
    }
}

fn updateMaskByAnnotationFilter(
    rows: &[&AnnotatedInterval],
    mask: &mut [bool],
    key: AnnotationKey,
    min: f64,
    max: f64,
) -> HtsResult<()> {
    for (row, reject) in rows.iter().zip(mask.iter_mut()) {
        if *reject {
            continue;
        }
        let AnnotationValue::Double(value) = row.getAnnotationMap().getValue(key)? else {
            return Err(illegalArgument(
                "Expected double-valued interval annotations.",
            ));
        };
        if !(min <= *value && *value <= max) {
            *reject = true;
        }
    }
    countNumberPassing(mask).map(|_| ())
}

fn countNumberPassing(mask: &[bool]) -> HtsResult<usize> {
    let count = mask.iter().filter(|&&v| !v).count();
    if count == 0 {
        return Err(user(
            "Bad input: Filtering removed all intervals.  Select less strict filtering criteria.",
        ));
    }
    Ok(count)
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
    let args = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    FilterIntervals::new(&args)?.doWork(&args)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
