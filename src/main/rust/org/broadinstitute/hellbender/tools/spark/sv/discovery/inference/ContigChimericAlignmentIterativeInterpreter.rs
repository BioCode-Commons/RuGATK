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

use crate::{
    simple_sv_type::{Deletion, DuplicationTandem, Insertion, Inversion},
    sv_break_end_type::ReferenceReader,
    sv_novel_adjacency::{failure, NovelAdjacencyAndAltHaplotype as Adjacency},
    sv_strand_switch::StrandSwitch,
    sv_type::SvType,
};

/// The iterative path produces one symbolic call. Its replacement and
/// strand-switch rules differ from the simple two-alignment interpreter.
pub fn inferSimpleTypeFromNovelAdjacency(
    event: &Adjacency, reference: &mut ReferenceReader<'_>,
) -> HtsResult<SvType> {
    let start = event.getLeftJustifiedLeftRefLoc().getEnd();
    let end = event.getLeftJustifiedRightRefLoc().getStart();
    if event.getStrandSwitch() != StrandSwitch::NO_SWITCH {
        return Ok(Inversion::new(event, end.wrapping_sub(start), reference)?.into());
    }
    const CLASS: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
    if start == end {
        if event.hasDuplicationAnnotation() {
            return Ok(DuplicationTandem::new(event, reference)?.into());
        }
        if !event.hasInsertedSequence() {
            return Err(failure(CLASS, format!("Something went wrong in type inference, there's suspected insertion happening but no inserted sequence could be inferred {event}")));
        }
        return Ok(Insertion::new(event, reference)?.into());
    }
    if event.hasDuplicationAnnotation() && event.hasInsertedSequence() {
        return Err(failure(CLASS, format!("Something went wrong in novel adjacency interpretation:  inferring simple SV type from a novel adjacency between two different reference locations, but annotated with both inserted sequence and duplication, which is NOT simple.\n{event}")));
    }
    Ok(Deletion::new(event, reference)?.into())
}

#[cfg(feature = "gkl-bgzf")]
pub fn gatherEvidence<'a>(
    contigs: impl IntoIterator<Item = &'a AlignedContig>, dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<crate::sv_chimeric_alignment_evidence::SimpleNovelAdjacencyAndChimericAlignmentEvidence>> {
    use crate::{
        structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
        sv_chimeric_alignment_evidence::EvidenceGroups,
    };
    let mut groups = EvidenceGroups::default();
    for contig in contigs {
        for chimera in parseOneContig(
            contig, dictionary, true, Args::DEFAULT_MIN_ALIGNMENT_LENGTH,
            Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD, true,
        )? {
            let key = Adjacency::fromChimera(&chimera, contig.getContigSequence(), dictionary)?;
            groups.add(key, chimera)?;
        }
    }
    Ok(groups.intoGroups())
}

#[cfg(feature = "gkl-bgzf")]
pub fn discoverVariantsFromChimeras<'a, F>(
    metadata: &crate::sv_discovery_input_metadata::SvDiscoveryInputMetaData<'_, '_, F>,
    contigs: impl IntoIterator<Item = &'a AlignedContig>,
    truth: Option<crate::sv_discovery_utils::TruthEvaluation<'_>>,
) -> HtsResult<Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>> {
    use crate::{failure::Failure, reference_spark_source::ReferenceSparkSource};
    let data = metadata.getReferenceData();
    let dictionary = data.getReferenceSequenceDictionaryBroadcast();
    let reference = data.getReferenceBroadcast();
    let sample = metadata.getSampleSpecificData();
    let groups = gatherEvidence(contigs, dictionary)?;
    crate::sv_discovery_utils::evaluateIntervalsAndNarls(
        metadata, groups.iter().map(|e| e.getNovelAdjacencyReferenceLocations()), truth,
    )?;
    groups.into_iter().map(|evidence| {
        let ty = inferSimpleTypeFromNovelAdjacency(
            evidence.getNovelAdjacencyReferenceLocations(),
            &mut |window| Ok(reference.getBases(window)?.as_ref().to_vec()),
        )?;
        evidence.produceAnnotatedVcFromAssemblyEvidence(
            &ty, dictionary, sample.getCnvCallsBroadcast(), sample.getSampleId(),
        )?.makeOwned().map_err(|e| Failure(3, e.to_string()))
    }).collect()
}
