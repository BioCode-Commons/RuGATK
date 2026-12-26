//! Mutect2 defaults to adaptive pruning. Fixed pruning is opt-in.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
};
use rupicard_jdk::java::io::file::file_name;

pub const DISABLE_ADAPTIVE_PRUNING: &str = "disable-adaptive-pruning";

#[derive(Clone, Default)]
pub struct MutectReadThreadingAssemblerArgumentCollection {
    pub assemblerArgs: ReadThreadingAssemblerArgumentCollection,
    pub disableAdaptivePruning: bool,
    // Inherited settings not represented by the older standard graph adapter.
    pub useLinkedDeBruijnGraph: bool,
    pub debugGraphTransformations: bool,
    pub disableArtificialHaplotypeRecovery: bool,
    pub graphOutput: Option<String>,
    pub haplotypeHistogramOutput: Option<String>,
}

impl MutectReadThreadingAssemblerArgumentCollection {
    pub fn makeReadThreadingAssembler(
        &self,
        logError: impl FnMut(&str),
    ) -> HtsResult<ReadThreadingAssembler> {
        let args = &self.assemblerArgs;
        let mut assembler = ReadThreadingAssembler::new(
            args,
            if self.disableAdaptivePruning {
                args.minPruneFactor
            } else {
                0
            },
            !self.disableAdaptivePruning,
            self.useLinkedDeBruijnGraph,
            logError,
        )?;
        assembler.setDebugGraphTransformations(self.debugGraphTransformations);
        assembler.setRecoverDanglingBranches(true);
        assembler.setRecoverAllDanglingBranches(args.recoverAllDanglingBranches);
        assembler.setMinDanglingBranchLength(args.minDanglingBranchLength);
        assembler.setArtificialHaplotypeRecoveryMode(self.disableArtificialHaplotypeRecovery)?;
        if let Some(file) = &self.graphOutput {
            assembler.setGraphWriter(file_name(file).into());
        }
        if let Some(file) = &self.haplotypeHistogramOutput {
            assembler.setDebugHistogramOutput(file_name(file).into());
        }
        Ok(assembler)
    }
}
