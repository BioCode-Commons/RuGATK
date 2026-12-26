//! AS_StrandOddsRatio reduction of one forward/reverse count pair.
#![allow(non_snake_case)]
use crate::gatk_vcf_constants::AS_STRAND_ODDS_RATIO_KEY;

pub(crate) fn getKeyNames() -> &'static [&'static str] {
    &[AS_STRAND_ODDS_RATIO_KEY]
}

pub(crate) fn calculateReducedData(table: [i32; 4]) -> f64 {
    crate::strand_odds_ratio::native::calculateSOR(table, f64::ln)
}
