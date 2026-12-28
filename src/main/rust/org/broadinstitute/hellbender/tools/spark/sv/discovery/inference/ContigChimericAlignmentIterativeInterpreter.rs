//! Ordered interval filtering for one existing alignment group.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_sv_type::SimpleSVType,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype as Adjacency,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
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
            let Some(next) = iter.next() else {
                return Ok(Vec::new());
            };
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
            if nextAlignmentMayBeInsertion(
                current,
                next,
                mapQualThresholdInclusive,
                uniqueRefSpanThreshold,
                filterWhollyContainedAlignments,
            ) {
                if iter.len() == 0 {
                    break;
                }
                insertionMappings.push(next.toPackedString());
                continue;
            }
        }
        let pair = SimpleChimera::new(
            current.clone(),
            next.clone(),
            Vec::new(),
            alignedContig.getContigName().to_owned(),
            NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME.into(),
            referenceDictionary,
        )?;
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
    first: &AlignmentInterval,
    second: &AlignmentInterval,
    minAlignLength: i32,
) -> bool {
    first
        .referenceSpan
        .size()
        .wrapping_sub(AlignmentInterval::overlapOnContig(first, second))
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

pub fn inferSimpleTypeFromNovelAdjacency(
    n: &Adjacency,
    reference: &impl ReferenceSparkSource,
) -> HtsResult<SimpleSVType> {
    let start = n.getLeftJustifiedLeftRefLoc().getEnd();
    let end = n.getLeftJustifiedRightRefLoc().getStart();
    if n.getStrandSwitch() != StrandSwitch::NO_SWITCH {
        return SimpleSVType::inversion(n, end.wrapping_sub(start), reference);
    }
    if start == end {
        if n.hasDuplicationAnnotation() {
            return SimpleSVType::duplicationTandem(n, reference);
        }
        if !n.hasInsertedSequence() {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Something went wrong in type inference, there's suspected insertion happening but no inserted sequence could be inferred {n}")));
        }
        return SimpleSVType::insertion(n, reference);
    }
    if n.hasDuplicationAnnotation() && n.hasInsertedSequence() {
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Something went wrong in novel adjacency interpretation:  inferring simple SV type from a novel adjacency between two different reference locations, but annotated with both inserted sequence and duplication, which is NOT simple.\n{n}")));
    }
    SimpleSVType::deletion(n, reference)
}

#[cfg(feature = "gkl-bgzf")]
use {
    crate::{
        structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
        sv_chimeric_alignment_evidence::SimpleNovelAdjacencyAndChimericAlignmentEvidence as Evidence,
        sv_discovery_input_metadata::SvDiscoveryInputMetaData as Metadata,
        sv_discovery_utils::evaluateIntervalsAndNarls, sv_novel_adjacency::ResolvedVariant,
    },
    ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    std::collections::HashMap,
};

#[cfg(feature = "gkl-bgzf")]
pub fn discoverVariantsFromChimeras<'a, F>(
    metadata: &Metadata<'_, '_, F>,
    alignedContigs: impl IntoIterator<Item = &'a AlignedContig>,
) -> HtsResult<Vec<VariantContext>> {
    discoverVariantsFromChimerasWithTruth(metadata, alignedContigs, None, 50)
}

#[cfg(feature = "gkl-bgzf")]
pub fn discoverVariantsFromChimerasWithTruth<'a, F>(
    metadata: &Metadata<'_, '_, F>,
    alignedContigs: impl IntoIterator<Item = &'a AlignedContig>,
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
) -> HtsResult<Vec<VariantContext>> {
    discoverVariantsFromChimerasInPartitions(
        metadata,
        alignedContigs,
        truthVCF,
        truthIntervalPadding,
        None,
    )
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn discoverVariantsFromChimerasInPartitions<'a, F>(
    metadata: &Metadata<'_, '_, F>,
    alignedContigs: impl IntoIterator<Item = &'a AlignedContig>,
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<Vec<VariantContext>> {
    let reference = metadata.getReferenceData();
    let dictionary = reference.getReferenceSequenceDictionaryBroadcast();
    let sample = metadata.getSampleSpecificData();
    let mut groups: Vec<(Adjacency, Vec<SimpleChimera>)> = Vec::new();
    let mut buckets: HashMap<i32, Vec<usize>> = HashMap::new();
    for contig in alignedContigs {
        if contig.getAlignments().len() < 2 {
            continue;
        }
        // This path uses fixed assembly thresholds even when the final
        // merged VCF filter has a caller-specified MQ or length.
        let pairs = parseOneContig(
            contig,
            dictionary,
            true,
            Args::DEFAULT_MIN_ALIGNMENT_LENGTH,
            Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD,
            true,
        )?;
        for pair in pairs {
            let key = Adjacency::new(&pair, contig.getContigSequence(), dictionary)?;
            let entries = buckets.entry(key.hashCode()).or_default();
            if let Some(&index) = entries
                .iter()
                .find(|&&index| groups[index].0.equals(Some(&key)))
            {
                groups[index].1.push(pair);
            } else {
                entries.push(groups.len());
                groups.push((key, vec![pair]));
            }
        }
    }

    if let Some(count) = partitions {
        groups = crate::spark_sharder::collectGrouped(groups, count, |(key, _)| key.hashCode());
    }
    let logger = metadata.getToolLogger();
    evaluateIntervalsAndNarls(
        sample.getAssembledIntervals(),
        groups.iter().map(|(key, _)| key),
        dictionary,
        truthVCF,
        truthIntervalPadding,
        |line| {
            if let Some(log) = logger {
                log(&line)
            }
        },
    )?;

    groups
        .into_iter()
        .map(|(novelty, pairs)| {
            let ty =
                inferSimpleTypeFromNovelAdjacency(&novelty, reference.getReferenceBroadcast())?;
            let evidence = Evidence::new(novelty, pairs);
            evidence
                .produceAnnotatedVcFromAssemblyEvidence(
                    &ResolvedVariant::Simple(ty),
                    dictionary,
                    sample.getCnvCallsBroadcast(),
                    sample.getSampleId(),
                )?
                .makeOwned()
                .map_err(|e| Failure(3, e.to_string()))
        })
        .collect()
}
