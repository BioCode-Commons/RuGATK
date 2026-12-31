//! HaplotypeCaller settings for the sequence and linked graph assemblers.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
};
#[derive(Default, Clone)]
pub struct HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub assemblerArgs: ReadThreadingAssemblerArgumentCollection,
    pub useAdaptivePruning: bool,
    pub useLinkedDeBruijnGraph: bool,
    pub disableArtificialHaplotypeRecovery: bool,
    pub doNotRecoverDanglingBranches: bool,
    pub haplotypeHistogramOutput: Option<std::path::PathBuf>,
}
impl HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub fn makeReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let opts = &self.assemblerArgs;
        let prune = if self.useAdaptivePruning {
            0
        } else {
            opts.minPruneFactor
        };
        let mut assembler = ReadThreadingAssembler::new(
            opts,
            prune,
            self.useAdaptivePruning,
            self.useLinkedDeBruijnGraph,
            |_| {},
        )?;
        assembler.setRecoverDanglingBranches(!self.doNotRecoverDanglingBranches);
        assembler.setRecoverAllDanglingBranches(opts.recoverAllDanglingBranches);
        assembler.setMinDanglingBranchLength(opts.minDanglingBranchLength);
        assembler.setArtificialHaplotypeRecoveryMode(self.disableArtificialHaplotypeRecovery)?;
        if let Some(path) = &self.haplotypeHistogramOutput {
            assembler.setDebugHistogramOutput(path.clone());
        }
        Ok(assembler)
    }
}
