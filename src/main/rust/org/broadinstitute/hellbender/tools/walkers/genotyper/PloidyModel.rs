//! The per-sample ploidy interface from GATK.
#![allow(non_snake_case)]
use crate::sample_list::{SampleList, SampleResult};

pub trait PloidyModel: SampleList {
    fn samplePloidy(&self, sampleIndex: i32) -> SampleResult<i32>;
    fn isHomogeneous(&self) -> bool;
    fn totalPloidy(&self) -> i32;
}
