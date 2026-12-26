#![allow(non_snake_case)]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};

pub const MINOR_ALLELE_FRACTION_PRIOR_ALPHA_LONG_NAME: &str = "minor-allele-fraction-prior-alpha";
pub const NUMBER_OF_SAMPLES_COPY_RATIO_LONG_NAME: &str = "number-of-samples-copy-ratio";
pub const NUMBER_OF_BURN_IN_SAMPLES_COPY_RATIO_LONG_NAME: &str =
    "number-of-burn-in-samples-copy-ratio";
pub const NUMBER_OF_SAMPLES_ALLELE_FRACTION_LONG_NAME: &str = "number-of-samples-allele-fraction";
pub const NUMBER_OF_BURN_IN_SAMPLES_ALLELE_FRACTION_LONG_NAME: &str =
    "number-of-burn-in-samples-allele-fraction";
pub const SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_COPY_RATIO_LONG_NAME: &str =
    "smoothing-credible-interval-threshold-copy-ratio";
pub const SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_ALLELE_FRACTION_LONG_NAME: &str =
    "smoothing-credible-interval-threshold-allele-fraction";
pub const MAXIMUM_NUMBER_OF_SMOOTHING_ITERATIONS_LONG_NAME: &str =
    "maximum-number-of-smoothing-iterations";
pub const NUMBER_OF_SMOOTHING_ITERATIONS_PER_FIT_LONG_NAME: &str =
    "number-of-smoothing-iterations-per-fit";

#[derive(Clone, Debug)]
pub struct SomaticModelingArgumentCollection {
    pub minorAlleleFractionPriorAlpha: f64,
    pub numSamplesCopyRatio: i32,
    pub numBurnInCopyRatio: i32,
    pub numSamplesAlleleFraction: i32,
    pub numBurnInAlleleFraction: i32,
    pub smoothingCredibleIntervalThresholdCopyRatio: f64,
    pub smoothingCredibleIntervalThresholdAlleleFraction: f64,
    pub maxNumSmoothingIterations: i32,
    pub numSmoothingIterationsPerFit: i32,
}

impl Default for SomaticModelingArgumentCollection {
    fn default() -> Self {
        Self {
            minorAlleleFractionPriorAlpha: 25.0,
            numSamplesCopyRatio: 100,
            numBurnInCopyRatio: 50,
            numSamplesAlleleFraction: 100,
            numBurnInAlleleFraction: 50,
            smoothingCredibleIntervalThresholdCopyRatio: 2.0,
            smoothingCredibleIntervalThresholdAlleleFraction: 2.0,
            maxNumSmoothingIterations: 25,
            numSmoothingIterationsPerFit: 0,
        }
    }
}

impl SomaticModelingArgumentCollection {
    pub fn validateArguments(&self) -> HtsResult<()> {
        if self.numSamplesCopyRatio <= self.numBurnInCopyRatio {
            return Err(illegalArgument("Number of copy-ratio samples must be greater than number of copy-ratio burn-in samples."));
        }
        if self.numSamplesAlleleFraction <= self.numBurnInAlleleFraction {
            return Err(illegalArgument("Number of allele-fraction samples must be greater than number of allele-fraction burn-in samples."));
        }
        Ok(())
    }
}
