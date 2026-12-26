//! GATK 4.7.0.0 ChromosomeCounts on the genotypes supplied by GenotypeGVCFs.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantAttributes, VariantContext, VariantContextUtils},
    vcf::VCFConstants,
};

pub fn getKeyNames() -> &'static [&'static str] {
    &[
        VCFConstants::ALLELE_NUMBER_KEY,
        VCFConstants::ALLELE_COUNT_KEY,
        VCFConstants::ALLELE_FREQUENCY_KEY,
    ]
}

pub fn annotate(vc: &VariantContext) -> HtsResult<VariantAttributes> {
    // As in Java, remove stale counts only from this annotation's fresh map.
    // An empty result leaves the input INFO fields untouched.
    let mut counts = VariantAttributes::new();
    if vc.hasGenotypes() {
        // This overload supplies the empty founder set, including all samples.
        VariantContextUtils::calculateChromosomeCounts(vc, &mut counts, true)
            .map_err(|e| Failure(3, e.to_string()))?;
    }
    Ok(counts)
}
