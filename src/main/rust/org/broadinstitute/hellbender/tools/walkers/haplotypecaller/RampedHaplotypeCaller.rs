//! Ramped caller overrides used by assembly traversal and checkpoint setup.
//! The common HC engine and its inputs are initialized before buildRamps.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    ramped_haplotype_caller_argument_collection::RampedHaplotypeCallerArgumentCollection,
    ramped_haplotype_caller_engine::RampedHaplotypeCallerEngine,
};
use std::path::Path;

pub fn nonRandomDownsamplingMode() -> bool {
    true
}

pub fn buildHaplotypeCallerEngine(
    rpArgs: &RampedHaplotypeCallerArgumentCollection,
    tmpDir: &Path,
) -> HtsResult<RampedHaplotypeCallerEngine> {
    RampedHaplotypeCallerEngine::buildRamps(rpArgs, tmpDir)
}
