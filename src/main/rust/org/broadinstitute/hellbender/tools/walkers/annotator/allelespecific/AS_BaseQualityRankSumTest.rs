//! Base quality rank-sum keys for the gVCF reduction path.
#![allow(non_snake_case)]
use crate::gatk_vcf_constants::{AS_BASE_QUAL_RANK_SUM_KEY, AS_RAW_BASE_QUAL_RANK_SUM_KEY};

pub(crate) fn getKeyNames() -> &'static [&'static str] {
    &[AS_BASE_QUAL_RANK_SUM_KEY]
}

pub(crate) fn getPrimaryRawKey() -> &'static str {
    AS_RAW_BASE_QUAL_RANK_SUM_KEY
}

pub(crate) const DESCRIPTION: &str =
    "allele specific Z-score from Wilcoxon rank sum test of each Alt Vs. Ref base qualities";
pub(crate) const RAW_DESCRIPTION: &str = "raw data for allele specific rank sum test of base qualities";
