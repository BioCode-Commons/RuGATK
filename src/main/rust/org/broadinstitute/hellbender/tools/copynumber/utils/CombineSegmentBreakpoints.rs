#![allow(non_snake_case)]
use crate::{
    annotated_interval_utils_native::{combineAndSortBreakpoints, overlapDetector},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    merge_annotated_regions::run,
    reference_context_native::ReferenceContext,
    region_annotated_interval::{AnnotatedInterval, Annotations},
    region_annotated_interval_collection::AnnotatedIntervalCollection,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::samtools::{
    util::Interval, SAMFileHeader, SAMSequenceDictionary, SamFileHeaderMerger, SortOrder,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_set::HashSet};
use std::{ffi::OsStr, path::Path, process::ExitCode, sync::Arc};

pub const COLUMNS_OF_INTEREST_LONG_NAME: &str = "columns-of-interest";
pub const LABELS_LONG_NAME: &str = "labels";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("reference", "R", false, false),
    Spec::new("segments", "", false, true).required(),
    Spec::new(LABELS_LONG_NAME, "", false, true),
    Spec::new(COLUMNS_OF_INTEREST_LONG_NAME, "", false, true).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn assertSequenceDictionaryCompatibility(
    first: &SAMFileHeader,
    second: &SAMFileHeader,
) -> HtsResult<()> {
    use SequenceDictionaryCompatibility::*;
    match compareDictionaries(&sequences(first.getSequenceDictionary())?,
        &sequences(second.getSequenceDictionary())?,true) {
        UNEQUAL_COMMON_CONTIGS => Err(user("Bad input: Input files had common contigs with different lengths in the sequence dictionaries.  Were these segment files generated with the same reference?")),
        OUT_OF_ORDER => Err(user("Bad input: Input files have different sequence dictionary ordering.  The risk of errors downstream is too high to continue.")),
        _ => Ok(()),
    }
}

fn createOutputSamFileHeader(
    first: SAMFileHeader,
    second: SAMFileHeader,
    reference: Option<&ReferenceContext>,
) -> HtsResult<SAMFileHeader> {
    assertSequenceDictionaryCompatibility(&first, &second)?;
    let merger = SamFileHeaderMerger::new(
        SortOrder::coordinate,
        [Arc::new(first), Arc::new(second)],
        true,
    )
    .map_err(|e| Failure(3, e.to_string()))?;
    let mut header = merger
        .getMergedHeader()
        .tryClone()
        .map_err(|e| Failure(3, e.to_string()))?;
    if header.getSequenceDictionary().getReferenceLength() == 0 {
        let reference = reference.ok_or_else(|| user("Bad input: Cannot assemble a reference dictionary.  In order to use this tool, one of the following conditions must be satisfied:  1)  One or both input files have a SAM File header ... 2)  A reference is provided (-R)"))?;
        header.setSequenceDictionary(reference.getSequenceDictionary()?.clone());
    }
    Ok(header)
}

fn missing(index: usize) -> Failure {
    Failure(
        3,
        format!(
            "java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {index}"
        ),
    )
}

type HeaderMap = Vec<(JStr, JStr)>;
fn inputToOutputHeaderMap(
    columns: &Annotations,
    other: &Annotations,
    labels: &[String],
    index: usize,
) -> HtsResult<HeaderMap> {
    // Collect identity mappings first, followed by the conflicting names.
    // Preserve JDK key order even when a label creates a new collision.
    let unsupported = |_| {
        Failure(
            69,
            "Unsupported Java HashSet collision tree in annotation keys.".into(),
        )
    };
    let mut keys = HashSet::new();
    for conflict in [false, true] {
        for k in columns
            .keys()
            .filter(|k| other.contains_key(*k) == conflict)
        {
            keys.add(k.clone()).map_err(unsupported)?;
        }
    }
    let keysInOrder = keys.iter().map_err(unsupported)?;
    keysInOrder
        .map(|key| {
            let outputName = if other.contains_key(key) {
                let label = if labels.is_empty() {
                    (index + 1).to_string()
                } else {
                    labels.get(index).ok_or_else(|| missing(index))?.to_owned()
                };
                JStr::from(format!("{key}_{label}").as_str())
            } else {
                key.clone()
            };
            Ok((key.clone(), outputName))
        })
        .collect()
}

fn annotateCombinedIntervals(
    first: &mut [AnnotatedInterval],
    second: &mut [AnnotatedInterval],
    inputToOutputHeaderMaps: [HeaderMap; 2],
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<AnnotatedInterval>> {
    let combinedIntervals = combineAndSortBreakpoints(first, second, dictionary)?;
    let detectors = [overlapDetector(first)?, overlapDetector(second)?];
    let segmentLists = [first, second];
    let mut result = Vec::with_capacity(combinedIntervals.len());
    for interval in combinedIntervals {
        let key = Interval::new(interval.getContig(), interval.getStart(), interval.getEnd());
        let mut intervalAnnotationMap = Annotations::new();
        for i in 0..2 {
            // IntervalUtils.createOverlapMap sorts matches in dictionary order.
            // The validated input slices are already sorted in that order.
            let matched = detectors[i]
                .getOverlaps(&key)
                .into_iter()
                .min()
                .map(|idx| &segmentLists[i][idx]);
            for (k, v) in &inputToOutputHeaderMaps[i] {
                let value = matched
                    .and_then(|row| row.getAnnotationValueOrDefault(k, Some("")))
                    .unwrap_or("");
                intervalAnnotationMap.insert(v.clone(), value.to_owned());
            }
        }
        result.push(AnnotatedInterval::new(interval, intervalAnnotationMap));
    }
    Ok(result)
}

fn traverse(
    args: &ParsedArguments,
    reference: Option<&ReferenceContext>,
    _: &Path,
    output: &Path,
) -> HtsResult<()> {
    let unsupported = |_| {
        Failure(
            69,
            "Unsupported Java HashSet collision tree in columns of interest.".into(),
        )
    };
    let mut requested = HashSet::new();
    for col in args.values(COLUMNS_OF_INTEREST_LONG_NAME) {
        requested
            .add(JStr::from(col.as_str()))
            .map_err(unsupported)?;
    }
    let columns: Vec<_> = requested.iter().map_err(unsupported)?.cloned().collect();
    let inputs = args.values("segments");
    let read = |i: usize| {
        let path = inputs.get(i).ok_or_else(|| missing(i))?;
        if path.contains("://") {
            return Err(Failure(
                69,
                "Only local annotated interval paths are available.".into(),
            ));
        }
        AnnotatedIntervalCollection::fromPath(Path::new(path), Some(&columns))
    };
    let (header1, keys1, mut first) = read(0)?.intoParts();
    let (header2, keys2, mut second) = read(1)?.intoParts();
    let header = createOutputSamFileHeader(header1, header2, reference)?;
    let unused: Vec<_> = columns
        .iter()
        .filter(|k| !keys1.contains(k) && !keys2.contains(k))
        .map(ToString::to_string)
        .collect();
    if !unused.is_empty() {
        return Err(user(format!("Bad input: Some columns of interest specified by the user were not seen in any input files: {}",unused.join(", "))));
    }
    let k1 = first.first().ok_or_else(|| missing(0))?.getAnnotations();
    let k2 = second.first().ok_or_else(|| missing(0))?.getAnnotations();
    let labels = args.values(LABELS_LONG_NAME);
    let maps = [
        inputToOutputHeaderMap(k1, k2, labels, 0)?,
        inputToOutputHeaderMap(k2, k1, labels, 1)?,
    ];
    let finalList = annotateCombinedIntervals(
        &mut first,
        &mut second,
        maps,
        header.getSequenceDictionary(),
    )?;
    let annotations = finalList
        .first()
        .ok_or_else(|| missing(0))?
        .getAnnotations()
        .keys()
        .cloned()
        .collect();
    AnnotatedIntervalCollection::create(finalList, header, annotations)?.write(output)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(run(args, FIELDS, traverse))
}
