//! HaplotypeCaller settings for the standard sequence-graph assembler.
#![allow(non_snake_case)]
use crate::{
    read_threading_assembler::ReadThreadingAssembler,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection,
    reference_types::HtsResult,
};
use jni::JNIEnv;
#[derive(Clone)]
pub struct HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub assemblerArgs: ReadThreadingAssemblerArgumentCollection,
    pub useAdaptivePruning: bool,
    pub doNotRecoverDanglingBranches: bool,
}
impl HaplotypeCallerReadThreadingAssemblerArgumentCollection {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            assemblerArgs: ReadThreadingAssemblerArgumentCollection::new(env)?,
            useAdaptivePruning: false,
            doNotRecoverDanglingBranches: false,
        })
    }
    pub fn makeReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let mut assembler =
            ReadThreadingAssembler::new(&self.assemblerArgs, self.useAdaptivePruning)?;
        assembler.setRecoverDanglingBranches(!self.doNotRecoverDanglingBranches);
        // In 4.7.0.0 the second setter enables recovery even when passed false.
        assembler.setRecoverAllDanglingBranches(self.assemblerArgs.recoverAllDanglingBranches);
        Ok(assembler)
    }
}
