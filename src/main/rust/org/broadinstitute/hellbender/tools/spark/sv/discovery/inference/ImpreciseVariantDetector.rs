//! Calls from the unconsumed evidence-target links, in paired tree order.
#![allow(non_snake_case)]
use crate::{
    annotated_variant_producer::produceAnnotatedVcFromEvidenceTargetLink,
    evidence_target_link::EvidenceTargetLink,
    failure::HtsResult,
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    reference_spark_source::ReferenceSparkSource,
    simple_sv_type::ImpreciseDeletion,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::variantcontext::VariantContext,
};

pub fn callImpreciseDeletionFromEvidenceLinks(
    evidenceTargetLinks: &PairedStrandedIntervalTree<EvidenceTargetLink>,
    dictionary: &SAMSequenceDictionary,
    reference: &impl ReferenceSparkSource,
    impreciseVariantEvidenceThreshold: i32,
    maxCallableImpreciseVariantDeletionSize: i32,
    mut info: impl FnMut(&str),
) -> HtsResult<Vec<VariantContext>> {
    let mut impreciseVariants = Vec::new();
    for (_, link) in evidenceTargetLinks.iterator() {
        if link.isImpreciseDeletion()
            && link.getDistance() < maxCallableImpreciseVariantDeletionSize
            && link.getReadPairs().wrapping_add(link.getSplitReads()) > impreciseVariantEvidenceThreshold
        {
            impreciseVariants.push(createImpreciseDeletionVariant(link, dictionary, reference)?);
        }
    }
    info(&format!("Called {} imprecise deletion variants", impreciseVariants.len()));
    Ok(impreciseVariants)
}

fn createImpreciseDeletionVariant(
    e: &EvidenceTargetLink,
    dictionary: &SAMSequenceDictionary,
    reference: &impl ReferenceSparkSource,
) -> HtsResult<VariantContext> {
    let pair = e.getPairedStrandedIntervals();
    // The size cutoff above uses the gap, but the reported SVLEN uses
    // the difference of interval midpoints and is negative for a deletion.
    let svLength = pair.getLeft().getInterval().midpoint()
        .wrapping_sub(pair.getRight().getInterval().midpoint());
    let svType = ImpreciseDeletion::new(e, svLength, dictionary, reference)?;
    produceAnnotatedVcFromEvidenceTargetLink(e, &svType)
}
