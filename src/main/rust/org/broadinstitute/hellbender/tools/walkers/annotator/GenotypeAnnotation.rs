//! GenotypeAnnotation.java for the no-read VariantAnnotator traversal.
use super::{variant_annotation::VariantAnnotation, HtsResult, VC};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, GenotypeBuilder};

pub(super) trait GenotypeAnnotation: VariantAnnotation {
    fn annotate(&mut self, vc: &VC, genotype: &Genotype, gb: &mut GenotypeBuilder)
        -> HtsResult<()>;
}

pub(super) fn annotateGenotypes(
    vc: VC,
    annotations: &mut [Box<dyn GenotypeAnnotation>],
    alleleDepths: bool,
) -> HtsResult<VC> {
    if annotations.is_empty() && !alleleDepths {
        return Ok(vc);
    }
    annotateGenotypesWith(vc, |vc, gt, gb| {
        for annot in &mut *annotations {
            annot.annotate(vc, gt, gb)?;
        }
        // VariantAnnotator.makeLikelihoods supplies all alleles but no reads
        // in a VCF-only traversal. A called sample gets one zero per allele.
        if alleleDepths && crate::depth_per_allele_by_sample::annotate(true, gt.isCalled(), true) {
            gb.AD(vec![
                crate::depth_per_allele_by_sample::INITIAL_DEPTH;
                vc.getAlleles().len()
            ]);
        }
        Ok(())
    })
}

pub(super) use crate::variant_annotator_engine_native::reads::annotateGenotypesWith;

pub(super) use crate::math_utils_native::normalizeSumToOne;
