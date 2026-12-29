//! VCF FORMAT header keys in the order declared by OrientationBiasReadCounts.
use crate::gatk_vcf_constants::{F1R2_KEY, F2R1_KEY};

pub(crate) const NAME: &str = "OrientationBiasReadCounts";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[F1R2_KEY, F2R1_KEY]
}
