#![allow(non_snake_case)]

pub const MAXIMUM_NUMBER_OF_SEGMENTS_PER_CHROMOSOME_LONG_NAME: &str =
    "maximum-number-of-segments-per-chromosome";
pub const KERNEL_VARIANCE_COPY_RATIO_LONG_NAME: &str = "kernel-variance-copy-ratio";
pub const KERNEL_VARIANCE_ALLELE_FRACTION_LONG_NAME: &str = "kernel-variance-allele-fraction";
pub const KERNEL_SCALING_ALLELE_FRACTION_LONG_NAME: &str = "kernel-scaling-allele-fraction";
pub const KERNEL_APPROXIMATION_DIMENSION_LONG_NAME: &str = "kernel-approximation-dimension";
pub const WINDOW_SIZE_LONG_NAME: &str = "window-size";
pub const NUMBER_OF_CHANGEPOINTS_PENALTY_FACTOR_LONG_NAME: &str =
    "number-of-changepoints-penalty-factor";

#[derive(Clone, Debug)]
pub struct SomaticSegmentationArgumentCollection {
    pub maxNumSegmentsPerChromosome: i32,
    pub kernelVarianceCopyRatio: f64,
    pub kernelVarianceAlleleFraction: f64,
    pub kernelScalingAlleleFraction: f64,
    pub kernelApproximationDimension: i32,
    pub windowSizes: Vec<i32>,
    pub numChangepointsPenaltyFactor: f64,
}

impl Default for SomaticSegmentationArgumentCollection {
    fn default() -> Self {
        Self {
            maxNumSegmentsPerChromosome: 1000,
            kernelVarianceCopyRatio: 0.0,
            kernelVarianceAlleleFraction: 0.025,
            kernelScalingAlleleFraction: 1.0,
            kernelApproximationDimension: 100,
            windowSizes: vec![8, 16, 32, 64, 128, 256],
            numChangepointsPenaltyFactor: 1.0,
        }
    }
}
