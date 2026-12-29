//! Gaussian kernel construction and adaptive truncation from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::{activity_profile::ActivityProfile, activity_profile_state::invalid};
use std::ops::{Deref, DerefMut};
use {ruhtsjdk::htsjdk::samtools::SAMFileHeader, std::sync::Arc};
pub const MAX_FILTER_SIZE: i32 = 50;
const MIN_PROB_TO_KEEP_IN_FILTER: f64 = 1e-5;
pub const DEFAULT_SIGMA: f64 = 17.0;

pub struct BandPassActivityProfile {
    profile: ActivityProfile,
    sigma: f64,
}
impl Deref for BandPassActivityProfile {
    type Target = ActivityProfile;
    fn deref(&self) -> &Self::Target {
        &self.profile
    }
}
impl DerefMut for BandPassActivityProfile {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.profile
    }
}
impl BandPassActivityProfile {
    pub fn new(
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
         header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        Self::withAdaptiveFilter(
            maxProbPropagationDistance,
            activeProbThreshold,
            maxFilterSize,
            sigma,
            true,
            header,
        )
    }
    pub fn withAdaptiveFilter(
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
        adaptiveFilterSize: bool,
         header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        let mut profile = ActivityProfile::new(
            maxProbPropagationDistance,
            activeProbThreshold,
            header,
        )?;
        if sigma < 0.0 || sigma.is_nan() {
            return Err(invalid("Sigma must be greater than or equal to 0"));
        }
        let full = Self::makeKernel(
            maxFilterSize,
            sigma,
        )?;
        let size = if adaptiveFilterSize {
            Self::determineFilterSize(&full, MIN_PROB_TO_KEEP_IN_FILTER)
        } else {
            maxFilterSize
        };
        profile.kernel = if size == maxFilterSize {
            full
        } else {
            Self::makeKernel(
                size,
                sigma,
            )?
        };
        Ok(Self { profile, sigma })
    }
    fn determineFilterSize(kernel: &[f64], min: f64) -> i32 {
        let middle = (kernel.len() - 1) / 2;
        let mut end = middle;
        while end > 0 && kernel[end - 1] >= min {
            end -= 1;
        }
        (middle - end) as i32
    }
    fn makeKernel(
        size: i32,
        sigma: f64,
    ) -> HtsResult<Vec<f64>> {
        let n = size.wrapping_mul(2).wrapping_add(1);
        if n < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {n}"),
            ));
        }
        {
            use rupicard_jdk::java::lang::math::exp_f64;
            // MathUtils.normalDistribution followed by normalizeSumToOne.
            if n > 0 && !sigma.is_finite() {
                return Err(invalid(
                    "mean, sd, or, x : Normal parameters must be well formatted (non-INF, non-NAN)",
                ));
            }
            let mut values = (0..n)
                .map(|x| {
                    let delta = f64::from(x) - f64::from(size);
                    exp_f64(-delta * delta / (2.0 * sigma * sigma))
                        / (sigma * std::f64::consts::TAU.sqrt())
                })
                .collect::<Vec<f64>>();
            let sum = crate::math_utils::sum(&values);
            if !(sum >= 0.0) {
                return Err(invalid(format!(
                    "Values in probability array sum to a negative number {}",
                    rupicard_jdk::java::lang::double::toString(sum)
                )));
            }
            for value in &mut values {
                *value /= sum;
            }
            Ok(values)
        }
    }
    pub fn getBandSize(&self) -> i32 {
        self.kernel.len() as i32
    }
    pub fn getFilteredSize(&self) -> i32 {
        self.getBandSize() / 2
    }
    pub fn getSigma(&self) -> f64 {
        self.sigma
    }
    pub fn getKernel(&self) -> &[f64] {
        &self.kernel
    }
}
