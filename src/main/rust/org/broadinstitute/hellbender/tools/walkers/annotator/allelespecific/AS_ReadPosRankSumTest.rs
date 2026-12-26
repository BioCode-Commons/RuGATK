//! Read position rank-sum keys for the gVCF reduction path.
#![allow(non_snake_case)]
use crate::gatk_vcf_constants::{AS_RAW_READ_POS_RANK_SUM_KEY, AS_READ_POS_RANK_SUM_KEY};

pub(crate) fn getKeyNames() -> &'static [&'static str] {
    &[AS_READ_POS_RANK_SUM_KEY]
}

pub(crate) fn getPrimaryRawKey() -> &'static str {
    AS_RAW_READ_POS_RANK_SUM_KEY
}

pub(crate) const DESCRIPTION: &str =
    "allele specific Z-score from Wilcoxon rank sum test of each Alt vs. Ref read position bias";
pub(crate) const RAW_DESCRIPTION: &str = "allele specific raw data for rank sum test of read position bias";
