//! GenotypeAnnotation.java for the no-read VariantAnnotator traversal.
use super::{variant_annotation::VariantAnnotation, Builder, HtsResult, VC};
use crate::{queryname_sam::exception, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, GenotypeBuilder, GenotypesContext};
use std::sync::Arc;

pub(super) trait GenotypeAnnotation: VariantAnnotation {
    fn annotate(&mut self, vc: &VC, genotype: &Genotype, gb: &mut GenotypeBuilder) -> HtsResult<()>;
}

pub(super) fn annotateGenotypes(
    vc: VC, annotations: &mut [Box<dyn GenotypeAnnotation>], alleleDepths: bool,
) -> HtsResult<VC> {
    if annotations.is_empty() && !alleleDepths { return Ok(vc); }
    annotateGenotypesWith(vc, |vc, gt, gb| {
        for annot in &mut *annotations { annot.annotate(vc, gt, gb)?; }
        // VariantAnnotator.makeLikelihoods supplies all alleles but no reads
        // in a VCF-only traversal. A called sample gets one zero per allele.
        if alleleDepths && crate::depth_per_allele_by_sample::annotate(true, gt.isCalled(), true) {
            gb.AD(vec![crate::depth_per_allele_by_sample::INITIAL_DEPTH; vc.getAlleles().len()]);
        }
        Ok(())
    })
}

pub(super) fn annotateGenotypesWith(
    vc: VC,
    mut annotate: impl FnMut(&VC, &Genotype, &mut GenotypeBuilder) -> HtsResult<()>,
) -> HtsResult<VC> {
    let mut genotypes = Vec::with_capacity(vc.getNSamples() as usize);
    for gt in vc.getGenotypes().iterator().map_err(internal)? {
        let mut gb = GenotypeBuilder::fromGenotype(gt);
        annotate(&vc, gt, &mut gb)?;
        genotypes.push(Arc::new(gb.make()));
    }
    let mut builder = Builder::fromOwnedVariant(vc);
    builder.genotypes(GenotypesContext::fromGenotypes(genotypes));
    builder.makeOwned().map_err(internal)
}

// MathUtils.normalizeSumToOne preserves input order, and the all-zero
// case produces NaN for each entry, just as division by zero does in Java.
pub(super) fn normalizeSumToOne(values: &mut [f64]) -> HtsResult<()> {
    let sum = values.iter().fold(0., |a, b| a + b);
    if !(sum >= 0.) {
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "Values in probability array sum to a negative number {}",
            rupicard_jdk::java::lang::double::toString(sum)
        )));
    }
    for v in values { *v /= sum; }
    Ok(())
}
