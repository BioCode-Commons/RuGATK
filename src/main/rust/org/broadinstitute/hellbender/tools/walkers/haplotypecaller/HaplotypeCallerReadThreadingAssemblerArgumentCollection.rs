//! HaplotypeCaller settings for the standard sequence-graph assembler.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
};
#[derive(Default)]
#[derive(Clone)]
pub struct HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub assemblerArgs: ReadThreadingAssemblerArgumentCollection,
    pub useAdaptivePruning: bool,
    pub doNotRecoverDanglingBranches: bool,
}
impl HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub fn makeReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let opts = &self.assemblerArgs;
        let prune = if self.useAdaptivePruning {
            0
        } else {
            opts.minPruneFactor
        };
        let mut assembler =
            ReadThreadingAssembler::new(opts, prune, self.useAdaptivePruning, false, |_| {})?;
        assembler.setRecoverDanglingBranches(!self.doNotRecoverDanglingBranches);
        assembler.setRecoverAllDanglingBranches(opts.recoverAllDanglingBranches);
        assembler.setMinDanglingBranchLength(opts.minDanglingBranchLength);
        Ok(assembler)
    }
}
