//! Hard clipping in the reference and alternate evidence groups.
#![allow(non_snake_case)]
use crate::{alignment_utils::getNumHardClippedBases, per_allele_annotation::Read};

pub fn getKeyNames() -> [&'static str; 1] {
    [crate::gatk_vcf_constants::CLIPPING_RANK_SUM_KEY]
}

pub fn getElementForRead(read: &Read) -> f64 {
    f64::from(getNumHardClippedBases(read.cigar))
}
