#![allow(non_snake_case)]
use crate::{
    annotated_interval_utils_native::{
        isReciprocalOverlap, overlapDetector, overlapSize, validateNoOverlappingIntervals,
    },
    called_copy_ratio_segment::Call,
    copy_number_argument_validation_utils::illegalArgument,
    failure::{Failure, HtsResult},
    region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_utils::sortLocatablesBySequenceDictionary,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::HashMap};

pub fn tagTumorSegmentsWithGermlineActivity(
    mut tumor: Vec<AnnotatedInterval>,
    mut normal: Vec<AnnotatedInterval>,
    callAnnotation: &JStr,
    dictionary: &SAMSequenceDictionary,
    outputAnnotationName: &JStr,
    paddingInBp: i32,
    reciprocalThreshold: f64,
) -> HtsResult<Vec<AnnotatedInterval>> {
    validateNoOverlappingIntervals(&tumor)?;
    validateNoOverlappingIntervals(&normal)?;
    if paddingInBp < 0 {
        return Err(illegalArgument(
            "padding must be greater than or equal to zero.",
        ));
    }
    if !(0.0..=1.0).contains(&reciprocalThreshold) {
        return Err(illegalArgument(
            "Reciprocal threshold must be between 0.0 and 1.0",
        ));
    }
    sortLocatablesBySequenceDictionary(&mut tumor, dictionary)?;
    sortLocatablesBySequenceDictionary(&mut normal, dictionary)?;
    if outputAnnotationName.as_units().is_empty() {
        return Err(illegalArgument("Output annotation name cannot be empty."));
    }
    if normal.iter().any(|r| {
        r.getAnnotationValue(callAnnotation)
            .is_none_or(str::is_empty)
    }) {
        return Err(illegalArgument(format!("All normal segments must have a call.  Call annotation (column header) name must be: {callAnnotation}")));
    }
    if tumor.iter().any(|r| {
        r.getAnnotationValue(callAnnotation)
            .is_none_or(str::is_empty)
    }) {
        return Err(illegalArgument(format!("All tumor segments must have a call.  Call annotation (column header) must be: {callAnnotation}")));
    }
    let merged = mergedRegionsByAnnotation(callAnnotation, &normal.iter().collect::<Vec<_>>())?;
    let detector = overlapDetector(&tumor)?;
    // Preserve HashMap.keySet order. When the threshold is below one half
    // two different matched regions can tag the same segment, and the last
    // normal call in the Java map wins.
    let mut groups = HashMap::new();
    for row in merged {
        if row.getAnnotationValue(callAnnotation) == Some(Call::NEUTRAL.getOutputString()) {
            continue;
        }
        let mut hits: Vec<_> = detector.getOverlaps(&row).into_iter().collect();
        hits.sort_unstable(); // tumor was already sorted by dictionary order.
        groups.put(row, hits).map_err(|_| unsupported())?;
    }
    let tags = createTumorSegmentsToGermlineTagMap(
        &groups,
        &tumor,
        paddingInBp,
        callAnnotation,
        reciprocalThreshold,
    )?;
    Ok(tumor
        .iter()
        .zip(tags)
        .map(|(region, tag)| {
            createTumorTaggedSegment(region, outputAnnotationName, tag.getOutputString())
        })
        .collect())
}

fn unsupported() -> Failure {
    Failure(
        69,
        "Unsupported Java HashMap collision tree in matched-segment selection.".into(),
    )
}

fn createTumorSegmentsToGermlineTagMap(
    groups: &HashMap<AnnotatedInterval, Vec<usize>>,
    tumor: &[AnnotatedInterval],
    padding: i32,
    key: &JStr,
    threshold: f64,
) -> HtsResult<Vec<Call>> {
    let mut result = vec![Call::NEUTRAL; tumor.len()];
    for (normal, indices) in groups.entrySet().map_err(|_| unsupported())? {
        let hits: Vec<_> = indices.iter().map(|&i| &tumor[i]).collect();
        let merged = mergedRegionsByAnnotation(key, &hits)?;
        let reciprocal = merged
            .iter()
            .any(|s| isReciprocalOverlap(s.getInterval(), normal.getInterval(), threshold));
        let startSeen = |s: &AnnotatedInterval| (s.getStart() - normal.getStart()).abs() <= padding;
        let endSeen = |s: &AnnotatedInterval| (s.getEnd() - normal.getEnd()).abs() <= padding;
        if reciprocal || hits.iter().any(|s| startSeen(s)) && hits.iter().any(|s| endSeen(s)) {
            let call = normal.getAnnotationValue(key).and_then(Call::fromOutputString)
                .ok_or_else(|| user(format!("Bad input: No call exists in normal segment.  Does normal input have a call field \"{key}\"?")))?;
            for &i in indices {
                let s = &tumor[i];
                let interior = normal.getStart() < s.getStart() && normal.getEnd() > s.getEnd();
                // Deliberately strict here, in contrast to isReciprocalOverlap.
                if (startSeen(s) || endSeen(s) || interior)
                    && f64::from(overlapSize(normal.getInterval(), s.getInterval()))
                        > f64::from(s.getInterval().size()) * threshold
                {
                    result[i] = call;
                }
            }
        }
    }
    Ok(result)
}

fn createTumorTaggedSegment(
    region: &AnnotatedInterval,
    key: &JStr,
    value: &str,
) -> AnnotatedInterval {
    let mut annotations = region.getAnnotations().clone();
    annotations.insert(key.clone(), value.to_owned());
    AnnotatedInterval::new(region.getInterval().clone(), annotations)
}

fn mergedRegionsByAnnotation(
    key: &JStr,
    rows: &[&AnnotatedInterval],
) -> HtsResult<Vec<AnnotatedInterval>> {
    let mut merged = Vec::new();
    let mut iter = rows.iter().copied().peekable();
    while let Some(first) = iter.next() {
        let mut end = first.getEnd();
        // The original groups consecutive equal calls even across a gap.
        while let Some(next) = iter.next_if(|s| isMergeableByAnnotation(key, first, s)) {
            end = next.getEnd();
        }
        let interval = SimpleInterval::new(Some(first.getContig()), first.getStart(), end)
            .map_err(illegalArgument)?;
        let call = first
            .getAnnotationValue(key)
            .ok_or_else(|| illegalArgument("Missing call annotation."))?;
        merged.push(AnnotatedInterval::new(
            interval,
            [(key.clone(), call.to_owned())].into(),
        ));
    }
    Ok(merged)
}

fn isMergeableByAnnotation(
    key: &JStr,
    left: &AnnotatedInterval,
    right: &AnnotatedInterval,
) -> bool {
    left.getContig() == right.getContig()
        && left.hasAnnotation(key)
        && left.getAnnotationValue(key) == right.getAnnotationValue(key)
}
