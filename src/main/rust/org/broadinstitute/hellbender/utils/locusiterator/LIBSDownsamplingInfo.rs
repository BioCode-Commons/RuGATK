//! Per-sample depth cap used by LocusIteratorByState.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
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
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: toCoverage must be at least -1 (special value) but was {toCoverage}")));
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
}
