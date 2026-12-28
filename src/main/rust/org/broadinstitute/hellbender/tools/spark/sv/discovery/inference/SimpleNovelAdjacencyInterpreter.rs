//! Infer simple adjacencies from assembly contigs with two usable alignments.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    reference_spark_source::ReferenceSparkSource,
    sv_chimeric_alignment_evidence::SimpleNovelAdjacencyAndChimericAlignmentEvidence as Evidence,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments as Contig,
    sv_novel_adjacency::{NovelAdjacencyAndAltHaplotype as Adjacency, ResolvedVariant},
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::collections::HashMap;
#[cfg(feature = "gkl-bgzf")]
use {
    crate::{
        sv_discovery_input_metadata::SvDiscoveryInputMetaData,
        sv_discovery_utils::evaluateIntervalsAndNarls,
    },
    ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
};

pub type Inferred = (Evidence, Vec<ResolvedVariant>);

pub fn getNovelAdjacencyAndEvidence(
    contig: &Contig,
    refSeqDict: &SAMSequenceDictionary,
) -> HtsResult<(Adjacency, SimpleChimera)> {
    let simpleChimera = contig.extractSimpleChimera(refSeqDict)?;
    let adjacency = Adjacency::new(&simpleChimera, contig.getContigSequence(), refSeqDict)?;
    Ok((adjacency, simpleChimera))
}

pub fn inferType(
    noveltyAndEvidence: (Adjacency, Vec<SimpleChimera>),
    reference: &impl ReferenceSparkSource,
) -> HtsResult<Inferred> {
    let (novelty, evidence) = noveltyAndEvidence;
    let types = novelty.toSimpleOrBNDTypes(reference)?;
    Ok((Evidence::new(novelty, evidence), types))
}

pub fn inferTypeFromSingleContigSimpleChimera<'a>(
    assemblyContigs: impl IntoIterator<Item = &'a Contig>,
    dictionary: &SAMSequenceDictionary,
    reference: &impl ReferenceSparkSource,
) -> HtsResult<Vec<Inferred>> {
    // Spark groups by equals, not by coordinates alone. Keep the evidence
    // and output groups in encounter order, independent of hash iteration.
    let mut groups: Vec<(Adjacency, Vec<SimpleChimera>)> = Vec::new();
    let mut buckets: HashMap<i32, Vec<usize>> = HashMap::new();
    for tig in assemblyContigs {
        if !SimpleChimera::splitPairStrongEnoughEvidenceForCA(
            tig.getHeadAlignment()?,
            tig.getTailAlignment()?,
        ) {
            continue;
        }
        let (key, evidence) = getNovelAdjacencyAndEvidence(tig, dictionary)?;
        let entries = buckets.entry(key.hashCode()).or_default();
        if let Some(&index) = entries
            .iter()
            .find(|&&index| groups[index].0.equals(Some(&key)))
        {
            groups[index].1.push(evidence);
        } else {
            entries.push(groups.len());
            groups.push((key, vec![evidence]));
        }
    }
    groups
        .into_iter()
        .map(|group| inferType(group, reference))
        .collect()
}

#[cfg(feature = "gkl-bgzf")]
fn evaluateNarls<F>(
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    inferred: &[Inferred],
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
) -> HtsResult<()> {
    let log = metadata.getToolLogger();
    evaluateIntervalsAndNarls(
        metadata.getSampleSpecificData().getAssembledIntervals(),
        inferred
            .iter()
            .map(|(novelty, _)| novelty.getNovelAdjacencyReferenceLocations()),
        metadata
            .getReferenceData()
            .getReferenceSequenceDictionaryBroadcast(),
        truthVCF,
        truthIntervalPadding,
        |line| {
            if let Some(logger) = log {
                logger(&line)
            }
        },
    )
}

#[cfg(feature = "gkl-bgzf")]
pub fn makeInterpretation<F>(
    contigsWithSimpleChimera: &[Contig],
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
) -> HtsResult<Vec<VariantContext>> {
    makeInterpretationWithTruth(contigsWithSimpleChimera, metadata, None, 50)
}

/// The local discovery argument collection does not carry truth-VCF
/// options. Expose them explicitly until the caller parses those fields.
#[cfg(feature = "gkl-bgzf")]
pub fn makeInterpretationWithTruth<F>(
    contigsWithSimpleChimera: &[Contig],
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
) -> HtsResult<Vec<VariantContext>> {
    makeInterpretationInPartitions(
        contigsWithSimpleChimera,
        metadata,
        truthVCF,
        truthIntervalPadding,
        None,
    )
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn makeInterpretationInPartitions<F>(
    contigsWithSimpleChimera: &[Contig],
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<Vec<VariantContext>> {
    let refs = metadata.getReferenceData();
    let dictionary = refs.getReferenceSequenceDictionaryBroadcast();
    let inferred = inferTypeFromSingleContigSimpleChimera(
        contigsWithSimpleChimera,
        dictionary,
        refs.getReferenceBroadcast(),
    )?;
    let inferred = if let Some(count) = partitions {
        crate::spark_sharder::collectGrouped(inferred, count, |(ev, _)| {
            ev.getNovelAdjacencyReferenceLocations().hashCode()
        })
    } else {
        inferred
    };
    evaluateNarls(metadata, &inferred, truthVCF, truthIntervalPadding)?;
    let sample = metadata.getSampleSpecificData();
    let mut variants = Vec::with_capacity(inferred.len());
    for (evidence, types) in inferred {
        variants.extend(evidence.toVariantContexts(
            &types,
            sample.getSampleId(),
            dictionary,
            sample.getCnvCallsBroadcast(),
        )?);
    }
    Ok(variants)
}
