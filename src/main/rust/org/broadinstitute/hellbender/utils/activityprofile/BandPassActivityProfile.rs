//! Gaussian kernel construction and adaptive truncation from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    activity_profile::ActivityProfile,
    activity_profile_state::invalid,
    math_utils::{normalDistribution, normalizeSumToOne},
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::ops::{Deref, DerefMut};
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
        env: &mut JNIEnv,
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
        header: &JObject,
    ) -> HtsResult<Self> {
        Self::withAdaptiveFilter(
            env,
            maxProbPropagationDistance,
            activeProbThreshold,
            maxFilterSize,
            sigma,
            true,
            header,
        )
    }
    pub fn withAdaptiveFilter(
        env: &mut JNIEnv,
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
        adaptiveFilterSize: bool,
        header: &JObject,
    ) -> HtsResult<Self> {
        let mut profile =
            ActivityProfile::new(env, maxProbPropagationDistance, activeProbThreshold, header)?;
        if sigma < 0.0 || sigma.is_nan() {
            return Err(invalid("Sigma must be greater than or equal to 0"));
        }
        let full = Self::makeKernel(env, maxFilterSize, sigma)?;
        let size = if adaptiveFilterSize {
            Self::determineFilterSize(&full, MIN_PROB_TO_KEEP_IN_FILTER)
        } else {
            maxFilterSize
        };
        profile.kernel = if size == maxFilterSize {
            full
        } else {
            Self::makeKernel(env, size, sigma)?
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
    fn makeKernel(env: &mut JNIEnv, size: i32, sigma: f64) -> HtsResult<Vec<f64>> {
        let n = size.wrapping_mul(2).wrapping_add(1);
        if n < 0 {
            return Err(Failure(
                3,
                format!("java.lang.NegativeArraySizeException: {n}"),
            ));
        }
        let values = (0..n)
            .map(|x| normalDistribution(env, size.into(), sigma, x.into()))
            .collect::<HtsResult<Vec<_>>>()?;
        normalizeSumToOne(env, &values)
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
