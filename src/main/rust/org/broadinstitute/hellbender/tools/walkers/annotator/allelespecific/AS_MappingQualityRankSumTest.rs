//! Mapping quality rank-sum keys for the gVCF reduction path.
#![allow(non_snake_case)]
use crate::gatk_vcf_constants::{AS_MAP_QUAL_RANK_SUM_KEY, AS_RAW_MAP_QUAL_RANK_SUM_KEY};

pub(crate) fn getKeyNames() -> &'static [&'static str] {
    &[AS_MAP_QUAL_RANK_SUM_KEY]
}

pub(crate) fn getPrimaryRawKey() -> &'static str {
    AS_RAW_MAP_QUAL_RANK_SUM_KEY
}

pub(crate) const DESCRIPTION: &str = "Allele-specific Mapping Quality Rank Sum";
pub(crate) const RAW_DESCRIPTION: &str = "Allele-specfic raw data for Mapping Quality Rank Sum";
