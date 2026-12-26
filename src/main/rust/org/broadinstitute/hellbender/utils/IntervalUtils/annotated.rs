//! IntervalUtils operations shared by annotated copy-number segment tools.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    region_annotated_interval::AnnotatedInterval,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::OverlapDetector;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet as JavaSet,
};

impl JavaHash for AnnotatedInterval {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for AnnotatedInterval {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}
impl std::hash::Hash for AnnotatedInterval {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        state.write_i32(self.hashCode());
    }
}

pub(crate) fn overlapDetector(rows: &[AnnotatedInterval]) -> HtsResult<OverlapDetector<usize>> {
    let mut detector = OverlapDetector::new(0, 0);
    for (i, row) in rows.iter().enumerate() {
        detector.addLhs(i, row).map_err(user)?;
    }
    Ok(detector)
}

pub(crate) fn validateNoOverlappingIntervals(rows: &[AnnotatedInterval]) -> HtsResult<()> {
    if rows.len() < 2 {
        return Ok(());
    }
    let distinct = rows.iter().collect::<std::collections::HashSet<_>>().len();
    if distinct != rows.len() {
        return Err(user(format!(
            "Bad input: Duplicate(s) detected in input:  {} intervals had {} duplicates.",
            rows.len(),
            rows.len() - distinct
        )));
    }
    let detector = overlapDetector(rows)?;
    for row in rows {
        let mut overlaps: Vec<_> = detector.getOverlaps(row).into_iter().collect();
        if overlaps.len() > 1 {
            overlaps.sort_by_key(|&i| (rows[i].getStart(), rows[i].getEnd()));
            let mut set = JavaSet::new();
            let unsupported = |_| {
                Failure(
                    69,
                    "Unsupported Java HashSet collision tree in overlap report.".into(),
                )
            };
            for i in overlaps {
                set.add(rows[i].clone()).map_err(unsupported)?;
            }
            let names = set
                .iter()
                .map_err(unsupported)?
                .map(ToString::to_string)
                .collect::<Vec<_>>();
            return Err(user(format!(
                "Bad input: Overlap detected in input:  {row} overlapped {}",
                names.join(", ")
            )));
        }
    }
    Ok(())
}

pub(crate) fn overlapSize(a: &SimpleInterval, b: &SimpleInterval) -> i32 {
    if a.getContig() != b.getContig() {
        return 0;
    }
    (a.getEnd().min(b.getEnd()) - a.getStart().max(b.getStart()) + 1).max(0)
}

pub(crate) fn isReciprocalOverlap(a: &SimpleInterval, b: &SimpleInterval, threshold: f64) -> bool {
    let common = overlapSize(a, b);
    threshold == 0.
        || (common > 0
            && f64::from(common) >= f64::from(b.size()) * threshold
            && f64::from(common) >= f64::from(a.size()) * threshold)
}

/// CombineSegmentBreakpoints projects its inputs onto SimpleIntervals before
/// checking for duplicates. Two rows with different calls can still be duplicates.
fn validateSortedIntervals(rows: &[AnnotatedInterval]) -> HtsResult<()> {
    let duplicates = rows
        .windows(2)
        .filter(|w| w[0].getInterval() == w[1].getInterval())
        .count();
    if duplicates > 0 {
        return Err(user(format!(
            "Bad input: Duplicate(s) detected in input:  {} intervals had {} duplicates.",
            rows.len(),
            duplicates
        )));
    }
    if let Some(pair) = rows
        .windows(2)
        .find(|w| w[0].getContig() == w[1].getContig() && w[0].getEnd() >= w[1].getStart())
    {
        #[derive(Clone)]
        struct Key<'a>(&'a SimpleInterval);
        impl JavaHash for Key<'_> {
            fn java_hash(&self) -> i32 {
                self.0.hashCode()
            }
        }
        impl JavaEq for Key<'_> {
            fn java_equals(&self, other: &Self) -> bool {
                self.0 == other.0
            }
        }
        let first = pair[0].getInterval();
        let mut set = JavaSet::new();
        let unsupported = |_| {
            Failure(
                69,
                "Unsupported Java HashSet collision tree in overlap report.".into(),
            )
        };
        for row in rows
            .iter()
            .filter(|r| overlapSize(first, r.getInterval()) > 0)
        {
            set.add(Key(row.getInterval())).map_err(unsupported)?;
        }
        let names = set
            .iter()
            .map_err(unsupported)?
            .map(|k| k.0.to_string())
            .collect::<Vec<_>>();
        return Err(user(format!(
            "Bad input: Overlap detected in input:  {first} overlapped {}",
            names.join(", ")
        )));
    }
    Ok(())
}

pub(crate) fn combineAndSortBreakpoints(
    first: &mut [AnnotatedInterval],
    second: &mut [AnnotatedInterval],
    dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    use crate::{
        copy_number_argument_validation_utils::illegalArgument,
        region_annotated_interval_utils::sortLocatablesBySequenceDictionary,
    };
    use std::collections::{BTreeMap, BTreeSet};
    #[derive(PartialEq, Eq, PartialOrd, Ord, Clone, Copy)]
    enum IntervalBreakpointType {
        Start,
        End,
    }
    use IntervalBreakpointType::*;

    sortLocatablesBySequenceDictionary(first, dictionary)?;
    sortLocatablesBySequenceDictionary(second, dictionary)?;
    validateSortedIntervals(first)?;
    validateSortedIntervals(second)?;
    if first.is_empty() || second.is_empty() {
        return Ok(first
            .iter()
            .chain(second.iter())
            .map(|r| r.getInterval().clone())
            .collect());
    }
    let mut contigToBreakpoints = BTreeMap::new();
    for row in first.iter().chain(second.iter()) {
        let contig = row.getContig();
        let key = (dictionary.getSequenceIndex(contig), contig);
        let points = contigToBreakpoints.entry(key).or_insert_with(BTreeSet::new);
        points.insert((row.getStart(), Start));
        points.insert((row.getEnd(), End));
    }
    let mut result = Vec::new();
    let mut unknown = false;
    for ((index, contig), points) in contigToBreakpoints {
        let mut numCurrentStarts = 0;
        let mut numCurrentEnds = 0;
        // A position can be both a start and an end. Start precedes End so
        // single-base segments are emitted exactly once.
        for (&(pos, here), &(nextPos, next)) in points.iter().zip(points.iter().skip(1)) {
            let isBetweenIntervals = here == End && next == Start;
            let start = pos.wrapping_add(i32::from(here == End));
            let end = nextPos.wrapping_sub(i32::from(next == Start));
            match here {
                Start => numCurrentStarts += 1,
                End => numCurrentEnds += 1,
            }
            if (!isBetweenIntervals || numCurrentStarts > numCurrentEnds) && start <= end {
                unknown |= index == -1;
                result
                    .push(SimpleInterval::new(Some(contig), start, end).map_err(illegalArgument)?);
            }
        }
    }
    if result.len() > 1 && unknown {
        return Err(illegalArgument(
            "Can't do comparison because Locatables' contigs not found in sequence dictionary",
        ));
    }
    Ok(result)
}
