//! Metropolis sampling with a diminishing adjustment to the proposal width.
#![allow(non_snake_case)]

use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult, param_utils,
    utils::GaussianSource,
};
use rupicard_jdk::java::{
    lang::math::{exp_f64, min_f64},
    util::random::Random,
};

const DEFAULT_OPTIMAL_ACCEPTANCE_RATE: f64 = 0.4;
const DEFAULT_TIME_SCALE: f64 = 20.0;
const DEFAULT_ADJUSTMENT_RATE: f64 = 1.0;

/// The two operations used on the caller's Commons Math RandomGenerator.
/// GATK's RandomGeneratorFactory delegates both to the same java.util.Random.
pub trait RandomGenerator: GaussianSource {
    fn nextDouble(&mut self) -> f64;
}

impl RandomGenerator for Random {
    fn nextDouble(&mut self) -> f64 {
        Random::nextDouble(self)
    }
}

pub struct AdaptiveMetropolisSampler {
    iteration: i32,
    lowerBound: f64,
    upperBound: f64,
    adjustmentRate: f64,
    timeScale: f64,
    stepSize: f64,
    xCurrent: f64,
}

impl AdaptiveMetropolisSampler {
    pub fn new(
        xInitial: f64,
        initialStepSize: f64,
        lowerBound: f64,
        upperBound: f64,
    ) -> HtsResult<Self> {
        Self::withAdjustment(
            xInitial,
            initialStepSize,
            lowerBound,
            upperBound,
            DEFAULT_ADJUSTMENT_RATE,
            DEFAULT_TIME_SCALE,
        )
    }

    pub fn withAdjustment(
        xInitial: f64,
        initialStepSize: f64,
        lowerBound: f64,
        upperBound: f64,
        adjustmentRate: f64,
        timeScale: f64,
    ) -> HtsResult<Self> {
        if !(lowerBound <= upperBound) {
            return Err(illegalArgument(
                "Maximum bound must be greater than or equal to minimum bound.",
            ));
        }
        param_utils::isPositive(initialStepSize, "Step size must be positive.")?;
        param_utils::isPositive(timeScale, "Time scale must be positive.")?;
        Ok(Self {
            iteration: 1,
            lowerBound,
            upperBound,
            adjustmentRate,
            timeScale,
            stepSize: initialStepSize,
            xCurrent: xInitial,
        })
    }

    /// The single-sample overload adjusts the width but leaves xCurrent alone.
    pub fn sample(
        &mut self,
        rng: &mut impl RandomGenerator,
        mut logPDF: impl FnMut(f64) -> HtsResult<f64>,
    ) -> HtsResult<f64> {
        // NormalDistribution(rng, 0, 1).sample() keeps the generator's cached
        // Gaussian. Preserve the addition of +0.0 even for a negative zero draw.
        let normal = 1.0 * rng.nextGaussian() + 0.0;
        let proposal = self.xCurrent + self.stepSize * normal;
        let acceptanceProbability = if proposal < self.lowerBound || self.upperBound < proposal {
            0.0
        } else {
            let proposed = logPDF(proposal)?;
            let current = logPDF(self.xCurrent)?;
            min_f64(1.0, exp_f64(proposed - current))
        };
        let correctionFactor = (acceptanceProbability - DEFAULT_OPTIMAL_ACCEPTANCE_RATE)
            * self.adjustmentRate
            * (self.timeScale / (self.timeScale + f64::from(self.iteration)));
        self.stepSize *= exp_f64(correctionFactor);
        self.iteration = self.iteration.wrapping_add(1);
        // Even an out-of-bounds proposal consumes a uniform draw.
        Ok(if rng.nextDouble() < acceptanceProbability {
            proposal
        } else {
            self.xCurrent
        })
    }

    pub fn sampleMany(
        &mut self,
        rng: &mut impl RandomGenerator,
        mut logPDF: impl FnMut(f64) -> HtsResult<f64>,
        numSamples: i32,
        numBurnIn: i32,
    ) -> HtsResult<Vec<f64>> {
        param_utils::isPositive(numSamples, "Number of samples must be positive.")?;
        param_utils::isPositiveOrZero(
            numBurnIn,
            "Number of burn-in samples must be non-negative.",
        )?;
        if numBurnIn >= numSamples {
            return Err(illegalArgument(
                "Number of samples must be greater than number of burn-in samples.",
            ));
        }
        let mut samples = Vec::with_capacity((numSamples - numBurnIn - 1) as usize);
        for i in 0..numSamples {
            self.xCurrent = self.sample(rng, &mut logPDF)?;
            // The Java loop also discards the sample at index numBurnIn.
            if i > numBurnIn {
                samples.push(self.xCurrent);
            }
        }
        Ok(samples)
    }
}
