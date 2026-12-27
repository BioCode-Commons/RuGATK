//! Ordered interval filtering for one existing alignment group.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub fn parseOneContig(
    alignedContig: &AlignedContig,
    referenceDictionary: &SAMSequenceDictionary,
    filterAlignmentByMqOrLength: bool,
    uniqueRefSpanThreshold: i32,
    mapQualThresholdInclusive: i32,
    filterWhollyContainedAlignments: bool,
) -> HtsResult<Vec<SimpleChimera>> {
    let intervals = alignedContig.getAlignments();
    if intervals.len() < 2 {
        return Ok(Vec::new());
    }
    let mut current = &intervals[0];
    let mut iter = intervals[1..].iter();
    if filterAlignmentByMqOrLength {
        while mapQualTooLow(current, mapQualThresholdInclusive) {
            let Some(next) = iter.next() else { return Ok(Vec::new()) };
            current = next;
        }
    }
    let mut results = Vec::with_capacity(intervals.len() - 1);
    let mut insertionMappings = Vec::new();
    while let Some(next) = iter.next() {
        if filterAlignmentByMqOrLength {
            if firstAlignmentIsTooShort(current, next, uniqueRefSpanThreshold)
                || AlignedContig::simpleChimeraWithStichableAlignments(current, next)?
            {
                continue;
            }
            if nextAlignmentMayBeInsertion(current, next, mapQualThresholdInclusive,
                uniqueRefSpanThreshold, filterWhollyContainedAlignments)
            {
                if iter.len() == 0 {
                    break;
                }
                insertionMappings.push(next.toPackedString());
                continue;
            }
        }
        let pair = SimpleChimera::new(current.clone(), next.clone(), Vec::new(),
            alignedContig.getContigName().to_owned(), NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME.into(),
            referenceDictionary)?;
        if pair.isNeitherIncompleteNorSimpleTranslocation() {
            results.push(pair);
        }
        current = next;
    }
    // All SimpleChimera instances reference the same Java list. They see
    // additions made after their construction as well as earlier entries.
    if !insertionMappings.is_empty() {
        for pair in &mut results {
            pair.insertionMappings.clone_from(&insertionMappings);
        }
    }
    Ok(results)
}

fn mapQualTooLow(aln: &AlignmentInterval, mapQThresholdInclusive: i32) -> bool {
    aln.mapQual < mapQThresholdInclusive
}

pub fn firstAlignmentIsTooShort(
    first: &AlignmentInterval, second: &AlignmentInterval, minAlignLength: i32,
) -> bool {
    first.referenceSpan.size().wrapping_sub(AlignmentInterval::overlapOnContig(first, second))
        < minAlignLength
}

pub fn nextAlignmentMayBeInsertion(
    current: &AlignmentInterval,
    next: &AlignmentInterval,
    mapQThresholdInclusive: i32,
    minAlignLength: i32,
    filterWhollyContained: bool,
) -> bool {
    mapQualTooLow(next, mapQThresholdInclusive)
        || firstAlignmentIsTooShort(next, current, minAlignLength)
        || (filterWhollyContained && (current.containsOnRef(next) || next.containsOnRef(current)))
}
