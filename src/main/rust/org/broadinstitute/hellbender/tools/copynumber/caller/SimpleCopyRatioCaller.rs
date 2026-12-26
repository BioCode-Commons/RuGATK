//! SimpleCopyRatioCaller.java, preserving encounter order and strict calling thresholds.
#![allow(non_snake_case)]
use crate::{
    called_copy_ratio_segment::{Call, CalledCopyRatioSegment},
    called_copy_ratio_segment_collection::CalledCopyRatioSegmentCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio_segment::{doubleStreamSum, CopyRatioSegment},
    copy_ratio_segment_collection::CopyRatioSegmentCollection,
    failure::HtsResult,
};
use rupicard_jdk::java::lang::math;

#[derive(Clone, Copy)]
struct Statistics {
    mean: f64,
    standardDeviation: f64,
}

struct Observation {
    length: f64,
    mean: f64,
}

impl Observation {
    fn fromSegment(segment: &CopyRatioSegment) -> Self {
        Self {
            length: f64::from(segment.getEnd() - segment.getStart() + 1),
            mean: math::pow_two_f64(segment.getMeanLog2CopyRatio()),
        }
    }
}

pub struct SimpleCopyRatioCaller<'a> {
    copyRatioSegments: &'a CopyRatioSegmentCollection,
    neutralSegmentCopyRatioLowerBound: f64,
    neutralSegmentCopyRatioUpperBound: f64,
    callingCopyRatioZScoreThreshold: f64,
    observations: Vec<Observation>,
    callingStatistics: Statistics,
}

impl<'a> SimpleCopyRatioCaller<'a> {
    pub fn new(
        copyRatioSegments: &'a CopyRatioSegmentCollection,
        neutralSegmentCopyRatioLowerBound: f64,
        neutralSegmentCopyRatioUpperBound: f64,
        outlierNeutralSegmentCopyRatioZScoreThreshold: f64,
        callingCopyRatioZScoreThreshold: f64,
    ) -> HtsResult<Self> {
        if !(neutralSegmentCopyRatioLowerBound >= 0.0) {
            return Err(illegalArgument(
                "Copy-neutral lower bound must be non-negative.",
            ));
        }
        if !(neutralSegmentCopyRatioLowerBound < neutralSegmentCopyRatioUpperBound) {
            return Err(illegalArgument(
                "Copy-neutral lower bound must be less than upper bound.",
            ));
        }
        if !(outlierNeutralSegmentCopyRatioZScoreThreshold > 0.0) {
            return Err(illegalArgument(
                "Outlier z-score threshold must be positive.",
            ));
        }
        if !(callingCopyRatioZScoreThreshold > 0.0) {
            return Err(illegalArgument(
                "Calling z-score threshold must be positive.",
            ));
        }

        // Each pow depends on a single input value and is shared by both
        // statistics passes and by makeCalls.
        let observations: Vec<_> = copyRatioSegments
            .getRecords()
            .iter()
            .map(Observation::fromSegment)
            .collect();
        let callingStatistics = Self::calculateCallingStatistics(
            &observations,
            neutralSegmentCopyRatioLowerBound,
            neutralSegmentCopyRatioUpperBound,
            outlierNeutralSegmentCopyRatioZScoreThreshold,
        );
        Ok(Self {
            copyRatioSegments,
            neutralSegmentCopyRatioLowerBound,
            neutralSegmentCopyRatioUpperBound,
            callingCopyRatioZScoreThreshold,
            observations,
            callingStatistics,
        })
    }

    pub fn makeCalls(&self) -> HtsResult<CalledCopyRatioSegmentCollection> {
        let threshold =
            self.callingStatistics.standardDeviation * self.callingCopyRatioZScoreThreshold;
        let records = self
            .copyRatioSegments
            .getRecords()
            .iter()
            .zip(&self.observations)
            .map(|(segment, obs)| {
                let copyRatioMean = obs.mean;
                let call = if self.neutralSegmentCopyRatioLowerBound <= copyRatioMean
                    && copyRatioMean <= self.neutralSegmentCopyRatioUpperBound
                {
                    Call::NEUTRAL
                } else {
                    let deviation = copyRatioMean - self.callingStatistics.mean;
                    if deviation < -threshold {
                        Call::DELETION
                    } else if deviation > threshold {
                        Call::AMPLIFICATION
                    } else {
                        Call::NEUTRAL
                    }
                };
                CalledCopyRatioSegment::new(segment.clone(), call)
            })
            .collect();
        CalledCopyRatioSegmentCollection::new(self.copyRatioSegments.getMetadata().clone(), records)
    }

    fn calculateCallingStatistics(
        observations: &[Observation],
        lower: f64,
        upper: f64,
        outlier: f64,
    ) -> Statistics {
        let mut neutral: Vec<_> = observations
            .iter()
            .filter(|s| lower <= s.mean && s.mean <= upper)
            .collect();
        let unfiltered = Self::calculateLengthWeightedStatistics(&neutral);
        neutral
            .retain(|s| (s.mean - unfiltered.mean).abs() <= unfiltered.standardDeviation * outlier);
        Self::calculateLengthWeightedStatistics(&neutral)
    }

    fn calculateLengthWeightedStatistics(segments: &[&Observation]) -> Statistics {
        let totalLength = doubleStreamSum(segments.iter().map(|s| s.length));
        let numSegments = segments.len() as f64;
        let mean = doubleStreamSum(segments.iter().map(|s| s.length * s.mean)) / totalLength;
        let squares = doubleStreamSum(segments.iter().map(|s| {
            let delta = s.mean - mean;
            s.length * (delta * delta)
        }));
        // For an empty or singleton set the upstream calculation intentionally
        // produces NaN. A NaN threshold makes both strict comparisons false.
        let standardDeviation =
            math::sqrt(squares / (((numSegments - 1.0) / numSegments) * totalLength));
        Statistics {
            mean,
            standardDeviation,
        }
    }
}
