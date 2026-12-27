//! SplitReadSite projections over a Java-compatible HashMap.
//! The iteration order is significant to the compensated floating sum.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::util::{hash_map::HashMap, hash_set::HashSet};
use std::fmt;

fn map_error(e: impl fmt::Display) -> Failure {
    Failure(3, e.to_string())
}
fn missing() -> Failure {
    Failure(
        3,
        "java.lang.IllegalArgumentException: Coverage missing for one or more samples".into(),
    )
}
pub struct SplitReadSite {
    position: i32,
    sampleCountsMap: HashMap<String, i32>,
}
impl SplitReadSite {
    pub fn new(position: i32, sampleCountsMap: HashMap<String, i32>) -> Self {
        Self {
            position,
            sampleCountsMap,
        }
    }
    pub fn getPosition(&self) -> i32 {
        self.position
    }
    pub fn getSampleCountsMap(&self) -> &HashMap<String, i32> {
        &self.sampleCountsMap
    }
    pub fn getSampleCountSum(&self, samples: &HashSet<String>) -> HtsResult<i32> {
        let mut sum = 0i32;
        for (key, n) in self.sampleCountsMap.entrySet().map_err(map_error)? {
            if samples.contains(key).map_err(map_error)? {
                sum = sum.wrapping_add(*n);
            }
        }
        Ok(sum)
    }
    /// None selects getNormalizedCountSum(Map), Some selects the overload
    /// that validates *every requested sample*, including unobserved ones.
    pub fn getNormalizedCountSum(
        &self,
        samples: Option<&HashSet<String>>,
        sampleCoverageMap: &HashMap<String, f64>,
    ) -> HtsResult<f64> {
        if let Some(selected) = samples {
            for key in selected.iter().map_err(map_error)? {
                if sampleCoverageMap.get(key).map_err(map_error)?.is_none() {
                    return Err(missing());
                }
            }
        }
        let (mut sum, mut correction, mut simple) = (0.0, 0.0, 0.0);
        for (key, n) in self.sampleCountsMap.entrySet().map_err(map_error)? {
            if let Some(selected) = samples {
                if !selected.contains(key).map_err(map_error)? {
                    continue;
                }
            }
            let coverage = sampleCoverageMap
                .get(key)
                .map_err(map_error)?
                .ok_or_else(missing)?;
            let value = f64::from(*n) / coverage;
            let adjusted = value - correction;
            let next = sum + adjusted;
            correction = (next - sum) - adjusted;
            sum = next;
            simple += value;
        }
        let corrected = sum - correction;
        Ok(if corrected.is_nan() && simple.is_infinite() {
            simple
        } else {
            corrected
        })
    }
    pub fn getCountSum(&self) -> HtsResult<i32> {
        Ok(self
            .sampleCountsMap
            .values()
            .map_err(map_error)?
            .copied()
            .fold(0, i32::wrapping_add))
    }
}
