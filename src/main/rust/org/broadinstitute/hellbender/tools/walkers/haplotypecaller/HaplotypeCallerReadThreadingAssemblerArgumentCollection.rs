//! HaplotypeCaller settings for the standard sequence-graph assembler.
#![allow(non_snake_case)]
#[cfg(not(feature = "htsjdk-jni"))]
use crate::{
    failure::HtsResult,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
};
#[cfg(feature = "htsjdk-jni")]
use crate::{
    read_threading_assembler::ReadThreadingAssembler,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    reference_types::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
#[cfg_attr(not(feature = "htsjdk-jni"), derive(Default))]
#[derive(Clone)]
pub struct HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub assemblerArgs: ReadThreadingAssemblerArgumentCollection,
    pub useAdaptivePruning: bool,
    pub doNotRecoverDanglingBranches: bool,
}
impl HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    #[cfg(feature = "htsjdk-jni")]
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            assemblerArgs: ReadThreadingAssemblerArgumentCollection::new(env)?,
            useAdaptivePruning: false,
            doNotRecoverDanglingBranches: false,
        })
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn makeReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let mut assembler =
            ReadThreadingAssembler::new(&self.assemblerArgs, self.useAdaptivePruning)?;
        assembler.setRecoverDanglingBranches(!self.doNotRecoverDanglingBranches);
        // In 4.7.0.0 the second setter enables recovery even when passed false.
        assembler.setRecoverAllDanglingBranches(self.assemblerArgs.recoverAllDanglingBranches);
        Ok(assembler)
    }
    #[cfg(not(feature = "htsjdk-jni"))]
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
