//! Gaussian kernel construction and adaptive truncation from GATK 4.7.0.0.
#![allow(non_snake_case)]
#[cfg(not(feature = "htsjdk-jni"))]
use crate::failure::{Failure, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use crate::math_utils::{normalDistribution, normalizeSumToOne};
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
use crate::{activity_profile::ActivityProfile, activity_profile_state::invalid};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
use std::ops::{Deref, DerefMut};
#[cfg(not(feature = "htsjdk-jni"))]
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
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
        #[cfg(feature = "htsjdk-jni")] header: &JObject,
        #[cfg(not(feature = "htsjdk-jni"))] header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        Self::withAdaptiveFilter(
            #[cfg(feature = "htsjdk-jni")]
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
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        maxProbPropagationDistance: i32,
        activeProbThreshold: f64,
        maxFilterSize: i32,
        sigma: f64,
        adaptiveFilterSize: bool,
        #[cfg(feature = "htsjdk-jni")] header: &JObject,
        #[cfg(not(feature = "htsjdk-jni"))] header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        let mut profile = ActivityProfile::new(
            #[cfg(feature = "htsjdk-jni")]
            env,
            maxProbPropagationDistance,
            activeProbThreshold,
            header,
        )?;
        if sigma < 0.0 || sigma.is_nan() {
            return Err(invalid("Sigma must be greater than or equal to 0"));
        }
        let full = Self::makeKernel(
            #[cfg(feature = "htsjdk-jni")]
            env,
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
                #[cfg(feature = "htsjdk-jni")]
                env,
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
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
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
        #[cfg(feature = "htsjdk-jni")]
        {
            let values = (0..n)
                .map(|x| normalDistribution(env, size.into(), sigma, x.into()))
                .collect::<HtsResult<Vec<_>>>()?;
            normalizeSumToOne(env, &values)
        }
        #[cfg(not(feature = "htsjdk-jni"))]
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
