//! Confidence intervals and support annotations for evidence-based SV calls.
#![allow(non_snake_case)]
use crate::{
    evidence_target_link::EvidenceTargetLink,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{CIEND, CIPOS, READ_PAIR_SUPPORT, SPLIT_READ_SUPPORT},
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    sv_context::SVContext,
    sv_interval::SVInterval,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMSequenceDictionary},
    variant::variantcontext::{StructuralVariantType, VariantContext, VariantContextBuilder},
};

pub use crate::structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection;
use crate::{
    gatksv_vcf_constants as C,
    structural_variant_filter::StructuralVariantFilter,
    structural_variation_discovery_arguments::STRUCTURAL_VARIANT_SIZE_LOWER_BOUND,
    sv_alignment_length_filter::SVAlignmentLengthFilter,
    sv_mapping_quality_filter::SVMappingQualityFilter,
};

pub fn filterMergedVariantList(
    variants: Vec<VariantContext>,
    discoveryArgs: &DiscoverVariantsFromContigAlignmentsArgumentCollection,
) -> HtsResult<Vec<VariantContext>> {
    let mut variantsWithFilterApplied = Vec::with_capacity(variants.len());
    let mq = SVMappingQualityFilter::new(discoveryArgs.minMQ);
    let length = SVAlignmentLengthFilter::new(discoveryArgs.minAlignLength);
    let filters: [&dyn StructuralVariantFilter; 2] = [&mq, &length];
    for variant in variants {
        let svType = variant.getAttributeAsString(C::SVTYPE, "");
        if matches!(svType.as_deref(), Some(C::SYMB_ALT_STRING_DEL | C::SYMB_ALT_STRING_INS | C::SYMB_ALT_STRING_DUP)) {
            let size = variant.getAttributeAsInt(C::SVLEN, 0).map_err(|e| Failure(3, e.to_string()))?;
            if size.wrapping_abs() < STRUCTURAL_VARIANT_SIZE_LOWER_BOUND {
                continue;
            }
        }
        variantsWithFilterApplied.push(applyFilters(variant, &filters)?);
    }
    Ok(variantsWithFilterApplied)
}

fn applyFilters(
    variantContext: VariantContext,
    filters: &[&dyn StructuralVariantFilter],
) -> HtsResult<VariantContext> {
    use rupicard_jdk::java::util::hash_set::HashSet;
    let mut appliedFilters = HashSet::new();
    let unsupported = |_| Failure(69, "SV filter labels require Java tree bin ordering".into());
    for filter in filters {
        if !filter.test(&variantContext)? {
            appliedFilters.add(filter.getName()).map_err(unsupported)?;
        }
    }
    if appliedFilters.isEmpty().map_err(unsupported)? {
        Ok(variantContext)
    } else {
        // Upstream replaces the filter set only when a predicate failed.
        let mut builder = VariantContextBuilder::fromOwnedVariant(variantContext);
        builder.filters(appliedFilters.iter().map_err(unsupported)?.copied());
        builder.makeOwned().map_err(|e| Failure(3, e.to_string()))
    }
}

pub fn produceAnnotatedVcFromEvidenceTargetLink(
    evidenceTargetLink: &EvidenceTargetLink,
    svType: &SvType,
) -> HtsResult<VariantContext> {
    let pair = evidenceTargetLink.getPairedStrandedIntervals();
    let left = pair.getLeft().getInterval();
    let right = pair.getRight().getInterval();
    let mut builder = svType.getBasicInformation();
    builder.attribute(CIPOS, produceCIInterval(left.midpoint(), left)?)
        .attribute(CIEND, produceCIInterval(right.midpoint(), right)?)
        .attribute(READ_PAIR_SUPPORT, evidenceTargetLink.getReadPairs())
        .attribute(SPLIT_READ_SUPPORT, evidenceTargetLink.getSplitReads());
    builder.makeOwned().map_err(|e| Failure(3, e.to_string()))
}

pub fn annotateBreakpointBasedCallsWithImpreciseEvidenceLinks(
    assemblyDiscoveredVariants: Vec<VariantContext>,
    evidenceTargetLinks: &mut PairedStrandedIntervalTree<EvidenceTargetLink>,
    metadata: Option<(&SAMFileHeader, i32)>,
    refDict: &SAMSequenceDictionary,
    assemblyImpreciseEvidenceOverlapUncertainty: i32,
    mut info: impl FnMut(&str),
) -> HtsResult<Vec<VariantContext>> {
    let originalEvidenceLinkSize = evidenceTargetLinks.size();
    let mut result = Vec::with_capacity(assemblyDiscoveredVariants.len());
    for variant in assemblyDiscoveredVariants {
        result.push(annotateWithImpreciseEvidenceLinks(
            variant, evidenceTargetLinks, refDict, metadata,
            assemblyImpreciseEvidenceOverlapUncertainty,
        )?);
    }
    info(&format!("Used {} evidence target links to annotate assembled breakpoints",
        originalEvidenceLinkSize - evidenceTargetLinks.size()));
    Ok(result)
}

fn annotateWithImpreciseEvidenceLinks(
    variant: VariantContext,
    evidenceTargetLinks: &mut PairedStrandedIntervalTree<EvidenceTargetLink>,
    referenceSequenceDictionary: &SAMSequenceDictionary,
    metadata: Option<(&SAMFileHeader, i32)>,
    defaultUncertainty: i32,
) -> HtsResult<VariantContext> {
    if variant.getStructuralVariantType().map_err(|e| Failure(3, e.to_string()))?
        != Some(StructuralVariantType::DEL) {
        return Ok(variant);
    }
    // Only the header's contig IDs and maximum median fragment size are used
    // from the caller's ReadMetadata. The reference dictionary may differ.
    let padding = metadata.map_or(defaultUncertainty, |(_, median)| median / 2);
    let pair = SVContext::of(&variant)?.getPairedStrandedIntervals(
        metadata.map(|(header, _)| header), referenceSequenceDictionary, padding,
    )?;
    // Java's overlap iterator visits the first matching right end of each
    // left interval and removes it before advancing. Retain that encounter order
    // and leave the other right ends available to later variants.
    let keys: Vec<_> = evidenceTargetLinks.overlappers(pair).map(|(key, _)| key).collect();
    let (mut readPairs, mut splitReads) = (0i32, 0i32);
    for key in keys {
        let entry = evidenceTargetLinks.remove(key)
            .ok_or_else(|| Failure(3, "Lost overlapping target link.".into()))?;
        readPairs = readPairs.wrapping_add(entry.getReadPairs());
        splitReads = splitReads.wrapping_add(entry.getSplitReads());
    }
    let mut builder = VariantContextBuilder::fromOwnedVariant(variant);
    if readPairs > 0 {
        builder.attribute(READ_PAIR_SUPPORT, readPairs);
    }
    if splitReads > 0 {
        builder.attribute(SPLIT_READ_SUPPORT, splitReads);
    }
    builder.makeOwned().map_err(|e| Failure(3, e.to_string()))
}

pub fn produceCIInterval(point: i32, ciInterval: SVInterval) -> HtsResult<String> {
    if ciInterval.getStart() > point || ciInterval.getEnd() < point {
        return Err(Failure(3, "java.lang.IllegalStateException: Interval must contain point".into()));
    }
    Ok(format!("{},{}", ciInterval.getStart().wrapping_sub(point),
                        ciInterval.getEnd().wrapping_sub(point)))
}
