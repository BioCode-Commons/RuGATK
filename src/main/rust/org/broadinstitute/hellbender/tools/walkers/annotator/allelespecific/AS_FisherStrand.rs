//! AS_FisherStrand reduction for the reference and one alternate allele.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_vcf_constants::AS_FISHER_STRAND_KEY, math_utils_native::Log10Math};

pub(crate) fn getKeyNames() -> &'static [&'static str] {
    &[AS_FISHER_STRAND_KEY]
}

pub(crate) fn calculateReducedData(table: [i32; 4], math: &Log10Math) -> HtsResult<f64> {
    // FisherStrand.phredForTable applies the identical 1e-320 lower
    // bound and QualityUtils scaling after normalizing a large table.
    crate::fisher_strand::native::phredForTable(table, math)
}
