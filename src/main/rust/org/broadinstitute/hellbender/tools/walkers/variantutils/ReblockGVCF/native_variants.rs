//! ReblockGVCF.cleanUpHighQualityVariant and its order-dependent writes.
#![allow(non_snake_case)]
use super::{
    addRefBlockIfNecessary, native_annotations::composeUpdatedAnnotations,
    native_genotypes::{element, error, genotype, getCalledGenotype, lowQualVariantToGQ0HomRef},
    native_subset::subsetAlleles, Options,
};
use crate::{
    failure::HtsResult,
    gatk_variant_context_utils_native::trimAlleles,
    genotype_gvcfs_header_native::GenotypeAnnotations,
    reblocking_gvcf_writer_native::ReblockingGVCFWriter,
    reference_context_native::ReferenceContext,
    variant_annotator_engine_native::InfoFieldAnnotation,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, GenotypesContext, VariantAttributes, VariantContext,
    VariantContextBuilder,
};
use std::sync::Arc;

fn getAllelesToDrop(
    variant: &VariantContext, calledGenotype: &Genotype, writer: &ReblockingGVCFWriter<'_>,
) -> Vec<Allele> {
    let called = calledGenotype.getAlleles();
    let mut drop: Vec<_> = variant.getAlternateAlleles().iter()
        .filter(|a| !a.isSymbolic() && !called.contains(a)).cloned().collect();
    // Unlike the low-quality overlap test, the upstream span deletion
    // check compares only the position of the last written site here.
    if called.contains(&Allele::SPAN_DEL) && (writer.siteOverlapsBuffer(variant)
        || writer.getVcfOutputEnd().is_none_or(|(_, end)| end < variant.getStart()))
    {
        drop.push(Allele::SPAN_DEL);
    }
    drop
}

// Java mutates the AD array held by updatedAllelesVC, but writes the
// adjusted DP to a new genotype. The two views below share the new AD
// array without mutating any record retained by the input reader.
fn removeNonRefADs(g: &Genotype, nonRefInd: i32) -> HtsResult<Option<(Genotype, Genotype)>> {
    let Some(ad) = g.getAD() else { return Ok(None); };
    if nonRefInd == -1 || ad.len() < nonRefInd as usize { return Ok(None); }
    let i = nonRefInd as usize;
    // Preserve the original >= check: an index equal to length throws.
    let count = element(ad, i)?;
    if count <= 0 { return Ok(None); }
    let mut ad = ad.to_vec();
    ad[i] = 0;
    let depth = if g.hasDP() {
        g.getDP().wrapping_sub(count)
    } else {
        crate::math_utils::sum_ints(&ad) as i32
    };
    let mut gb = GenotypeBuilder::fromGenotype(g);
    let annotationView = gb.AD(ad).make();
    Ok(Some((annotationView, gb.DP(depth).make())))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn cleanUpHighQualityVariant(
    variant: &VariantContext, options: &Options, alleleBasedLengthAnnots: &[String],
    annotations: &[InfoFieldAnnotation], genotypes: &GenotypeAnnotations,
    writer: &mut ReblockingGVCFWriter<'_>, reference: &mut ReferenceContext,
) -> HtsResult<Option<VariantContext>> {
    let called = getCalledGenotype(variant, options)?;
    let mut builder = VariantContextBuilder::fromVariant(variant);
    builder.attributes(None::<&VariantAttributes>);
    let drop = getAllelesToDrop(variant, &called, writer);
    let relevantIndices;
    let mut updated = if !drop.is_empty() && !options.keepAllAlts {
        // Subset the original genotype likelihoods, not the recalled GT.
        // Save indices before right trimming changes allele identity.
        let indices: Vec<_> = variant.getAlleles().iter().enumerate()
            .filter_map(|(i, allele)| (!drop.contains(allele)).then_some(i)).collect();
        let keep: Vec<_> = indices.iter().map(|&i| variant.getAlleles()[i].clone()).collect();
        let gc = subsetAlleles(variant, called.getPloidy(), &keep, &indices, alleleBasedLengthAnnots)?;
        let first = gc.get(0).map_err(error)?;
        if first.isHomRef() || !first.hasGQ() || first.getAlleles().contains(&Allele::NO_CALL) {
            if !options.dropLowQuals {
                let overlappingEnd = writer.getVcfOutputEnd()
                    .filter(|(contig, _)| *contig == variant.getContig()).map(|(_, end)| end);
                if let Some(block) = lowQualVariantToGQ0HomRef(variant, options, overlappingEnd, reference)? {
                    writer.add(block.makeOwned().map_err(error)?, reference)?;
                }
            }
            return Ok(None);
        }
        builder.genotypes(gc).alleles(keep);
        let trimmed = trimAlleles(builder.makeOwned().map_err(error)?, false, true)?;
        relevantIndices = indices;
        let depth = if variant.hasAttribute("DP") {
            variant.getAttributeAsInt("DP", 0).map_err(error)?
        } else if called.hasDP() {
            called.getDP()
        } else {
            0
        };
        addRefBlockIfNecessary(variant, &drop, &trimmed, depth, options, writer, reference)?;
        trimmed
    } else {
        // composeUpdatedAnnotations only checks length on this branch.
        // ReblockGVCF nevertheless initializes every entry to zero.
        relevantIndices = vec![0; variant.getAlleles().len()];
        builder.genotypeList([called]);
        builder.makeOwned().map_err(error)?
    };

    let current = genotype(&updated)?;
    let nonRef = updated.getAlleleIndex(&Allele::NON_REF_ALLELE);
    let mut output = match removeNonRefADs(current, nonRef)? {
        Some((forAnnotations, forOutput)) => {
            updated = updated.withGenotypesOwned(GenotypesContext::fromGenotypes(
                vec![Arc::new(forAnnotations)],
            )).map_err(error)?;
            Arc::new(forOutput)
        }
        None => Arc::clone(current),
    };
    if options.addFiltersToFormatField {
        let mut gb = GenotypeBuilder::fromGenotype(&output);
        output = Arc::new(gb.filters(updated.filtersInIterationOrder()).make());
    }
    let mut attrs = VariantAttributes::new();
    composeUpdatedAnnotations(
        &mut attrs, options.doQualApprox, options.posteriorsKey.as_deref(), variant,
        annotations, genotypes, &relevantIndices, &updated, &options.annotationsToKeep,
    )?;
    let mut builder = VariantContextBuilder::fromOwnedVariant(updated);
    builder.genotypeList([output]).attributes(&attrs);
    if !options.keepFilters { builder.unfiltered(); }
    builder.makeOwned().map(Some).map_err(error)
}
