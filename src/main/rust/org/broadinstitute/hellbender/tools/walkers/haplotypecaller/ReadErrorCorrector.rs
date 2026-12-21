//! Error correction before assembly does not change the reads used for genotyping.
#![allow(non_snake_case)]
use crate::{
    assembly_based_caller_utils::{projectReads, AssemblyRead},
    assembly_region::AssemblyRegion,
    reference_types::HtsResult,
};
use jni::{objects::GlobalRef, JNIEnv};

pub trait ReadErrorCorrector {
    /// The records in both collections are HTSJDK SAMRecord objects.
    fn correctReads(&mut self, env: &mut JNIEnv, reads: &[GlobalRef]) -> HtsResult<Vec<GlobalRef>>;

    /// The assembler consumes bases, qualities and alignment coordinates only.
    /// A corrector that already has these fields can return them directly,
    /// without reading each corrected SAMRecord through JNI a second time.
    fn correctReadsForAssembly(
        &mut self,
        env: &mut JNIEnv,
        region: &AssemblyRegion,
        projection: Option<Vec<AssemblyRead>>,
    ) -> HtsResult<Vec<AssemblyRead>> {
        drop(projection);
        let corrected = self.correctReads(env, region.readsSlice())?;
        projectReads(env, region, &corrected)
    }
}
