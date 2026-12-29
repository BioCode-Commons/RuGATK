//! Hard clipping in the reference and alternate evidence groups.
#![allow(non_snake_case)]
use crate::{alignment_utils::getNumHardClippedBases, cigar_utils::CigarElement};

pub const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::CLIPPING_RANK_SUM_KEY]
}

pub fn getElementForRead(cigar: &[CigarElement]) -> f64 {
    f64::from(getNumHardClippedBases(cigar))
}
