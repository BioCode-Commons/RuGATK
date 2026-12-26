#![allow(non_snake_case)]

pub const MINIMUM_TOTAL_ALLELE_COUNT_CASE_LONG_NAME: &str = "minimum-total-allele-count-case";
pub const MINIMUM_TOTAL_ALLELE_COUNT_NORMAL_LONG_NAME: &str = "minimum-total-allele-count-normal";
pub const GENOTYPING_HOMOZYGOUS_LOG_RATIO_THRESHOLD_LONG_NAME: &str =
    "genotyping-homozygous-log-ratio-threshold";
pub const GENOTYPING_BASE_ERROR_RATE_LONG_NAME: &str = "genotyping-base-error-rate";

#[derive(Clone, Debug)]
pub struct SomaticGenotypingArgumentCollection {
    pub minTotalAlleleCountCase: i32,
    pub minTotalAlleleCountNormal: i32,
    pub genotypingHomozygousLogRatioThreshold: f64,
    pub genotypingBaseErrorRate: f64,
}

impl Default for SomaticGenotypingArgumentCollection {
    fn default() -> Self {
        Self {
            minTotalAlleleCountCase: 0,
            minTotalAlleleCountNormal: 30,
            genotypingHomozygousLogRatioThreshold: -10.0,
            genotypingBaseErrorRate: 0.05,
        }
    }
}
