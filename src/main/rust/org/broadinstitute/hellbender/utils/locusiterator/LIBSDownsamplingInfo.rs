//! Per-sample depth cap used by LocusIteratorByState.
#![allow(non_snake_case)]
use crate::{
    downsample_type::DownsampleType,
    downsampling_method::DownsamplingMethod,
    failure::{Failure, HtsResult},
};
#[derive(Debug, Clone, Copy)]
pub struct LIBSDownsamplingInfo {
    performDownsampling: bool,
    toCoverage: i32,
}
impl LIBSDownsamplingInfo {
    pub const NO_DOWNSAMPLING: Self = Self {
        performDownsampling: false,
        toCoverage: -1,
    };
    pub fn new(performDownsampling: bool, toCoverage: i32) -> HtsResult<Self> {
        if toCoverage < -1 {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException: toCoverage must be at least -1 (special value) but was {toCoverage}"
                ),
            ));
        }
        Ok(Self {
            performDownsampling,
            toCoverage,
        })
    }
    pub fn isPerformDownsampling(&self) -> bool {
        self.performDownsampling
    }
    pub fn getToCoverage(&self) -> i32 {
        self.toCoverage
    }

    pub fn toDownsamplingInfo(downsamplingMethod: Option<&DownsamplingMethod>) -> HtsResult<Self> {
        let coverage = downsamplingMethod
            .filter(|method| method.r#type == DownsampleType::BY_SAMPLE)
            .and_then(|method| method.toCoverage);
        // The conversion uses 0 for disabled settings. The separate
        // NO_DOWNSAMPLING constant carries the explicit -1 sentinel.
        Self::new(coverage.is_some(), coverage.unwrap_or(0))
    }
}
