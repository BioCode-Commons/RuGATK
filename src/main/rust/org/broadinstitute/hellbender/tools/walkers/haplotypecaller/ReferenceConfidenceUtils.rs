//! GATK 4.7.0.0 ReferenceConfidenceUtils.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext, VariantContextBuilder};

pub fn addNonRefSymbolicAllele(mergedVC: VariantContext) -> HtsResult<VariantContext> {
    // ListUtils.union concatenates. In particular a duplicate NON_REF must
    // reach the VariantContext validation rather than being suppressed.
    let mut alleles = Vec::with_capacity(mergedVC.getAlleles().len() + 1);
    alleles.extend_from_slice(mergedVC.getAlleles());
    alleles.push(Allele::NON_REF_ALLELE);
    let mut builder = VariantContextBuilder::fromOwnedVariant(mergedVC);
    builder.alleles(alleles);
    builder.makeOwned().map_err(|e| {
        Failure(
            3,
            match e.getMessage() {
                Some(message) => format!("{}: {message}", e.className()),
                None => e.className().into(),
            },
        )
    })
}
