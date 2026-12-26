#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    region_annotated_interval::AnnotatedInterval, simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_jdk::java::lang::j_str::JStr;
use std::collections::BTreeSet;

fn getDistance(left: &AnnotatedInterval, right: &AnnotatedInterval) -> i64 {
    if left.getContig() != right.getContig() {
        return i64::MAX;
    }
    let start = left.getStart().max(right.getStart());
    let end = left.getEnd().min(right.getEnd());
    (i64::from(start) - i64::from(end)).max(0)
}

fn isMergeByAnnotation(
    left: &AnnotatedInterval,
    right: &AnnotatedInterval,
    maxDistance: i32,
    names: &[JStr],
) -> bool {
    getDistance(left, right) <= i64::from(maxDistance)
        && names
            .iter()
            .all(|key| left.getAnnotationValue(key) == right.getAnnotationValue(key))
}

fn renderConflict(s1: &str, s2: &str, separator: &str) -> String {
    let mut sorted = BTreeSet::new();
    for s in [s1, s2] {
        if s.is_empty() {
            continue;
        }
        let mut parts = s.split(separator).peekable();
        while let Some(v) = parts.next() {
            if !v.is_empty() || parts.peek().is_none() {
                sorted.insert(JStr::from(v));
            }
        }
    }
    sorted
        .into_iter()
        .map(|s| s.to_string())
        .collect::<Vec<_>>()
        .join(separator)
}

fn mergeIntervals(left: &SimpleInterval, right: &SimpleInterval) -> HtsResult<SimpleInterval> {
    if left.getContig() != right.getContig() {
        return Err(illegalArgument(format!(
            "Cannot join segments {left} and {right} on different chromosomes."
        )));
    }
    SimpleInterval::new(
        Some(left.getContig()),
        left.getStart().min(right.getStart()),
        left.getEnd().max(right.getEnd()),
    )
    .map_err(illegalArgument)
}

fn merge(
    left: &AnnotatedInterval,
    right: &AnnotatedInterval,
    separator: &str,
) -> HtsResult<AnnotatedInterval> {
    let interval = mergeIntervals(left.getInterval(), right.getInterval())?;
    let mut annotations = left.getAnnotations().clone();
    for (key, value) in right.getAnnotations() {
        if let Some(old) = annotations.get_mut(key) {
            *old = renderConflict(old, value, separator);
        } else {
            annotations.insert(key.clone(), value.clone());
        }
    }
    Ok(AnnotatedInterval::new(interval, annotations))
}

pub fn sortLocatablesBySequenceDictionary(
    records: &mut [AnnotatedInterval],
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<()> {
    if records.len() > 1
        && records
            .iter()
            .any(|r| dictionary.getSequenceIndex(r.getContig()) == -1)
    {
        return Err(illegalArgument(
            "Can't do comparison because Locatables' contigs not found in sequence dictionary",
        ));
    }
    records.sort_by_cached_key(|r| {
        (
            dictionary.getSequenceIndex(r.getContig()),
            r.getStart(),
            r.getEnd(),
        )
    });
    Ok(())
}

pub fn mergeRegions(
    initialRegions: Vec<AnnotatedInterval>,
    dictionary: &SAMSequenceDictionary,
    separator: &str,
) -> HtsResult<Vec<AnnotatedInterval>> {
    // Intersecting inclusive intervals have distance zero. Abutting intervals
    // have distance one and are kept separate by IntervalUtils.overlaps.
    mergeRegionsByAnnotation(initialRegions, dictionary, &[], separator, 0)
}

pub fn mergeRegionsByAnnotation(
    mut initialRegions: Vec<AnnotatedInterval>,
    dictionary: &SAMSequenceDictionary,
    annotationNames: &[JStr],
    separator: &str,
    maxDistanceInBp: i32,
) -> HtsResult<Vec<AnnotatedInterval>> {
    if maxDistanceInBp < 0 {
        return Err(illegalArgument(
            "Cannot have a negative value for distance.",
        ));
    }
    sortLocatablesBySequenceDictionary(&mut initialRegions, dictionary)?;
    let mut segments = initialRegions.into_iter().peekable();
    let mut result = Vec::new();
    while let Some(mut current) = segments.next() {
        while let Some(next) =
            segments.next_if(|r| isMergeByAnnotation(&current, r, maxDistanceInBp, annotationNames))
        {
            current = merge(&current, &next, separator)?;
        }
        result.push(current);
    }
    Ok(result)
}
