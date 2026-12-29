//! GenotypeGVCFs branch for an absent likelihood matrix. The read-backed
//! annotation is a separate operation and is not implemented in this module.
#![allow(non_snake_case)]
use super::{info_field_annotation::Fields, HtsResult, VC};
use crate::{gatk_vcf_constants::AS_UNIQUE_ALT_READ_SET_COUNT_KEY, queryname_sam::exception};

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[AS_UNIQUE_ALT_READ_SET_COUNT_KEY]
}

pub(super) fn annotateWithoutLikelihoods(vc: &VC, fields: &mut Fields) -> HtsResult<()> {
    // UniqueAltReadCount dereferences the null likelihoods within
    // its per-ALT lambda. An empty list instead encodes as "".
    if !vc.getAlternateAlleles().is_empty() {
        return Err(exception("java.lang.NullPointerException", concat!(
            "Cannot invoke \"org.broadinstitute.hellbender.utils.genotyper.",
            "AlleleLikelihoods.bestAllelesBreakingTies()\" because \"likelihoods\" is null"
        )));
    }
    fields.push((AS_UNIQUE_ALT_READ_SET_COUNT_KEY, String::new().into()));
    Ok(())
}
