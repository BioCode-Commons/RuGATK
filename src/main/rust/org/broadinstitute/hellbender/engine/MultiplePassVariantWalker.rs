//! MultiplePassVariantWalker.traverse shares its filter and reads the driving source for each pass.
#![allow(non_snake_case)]
use crate::{
    command_line_program::toolInfo, reference_types::HtsResult, variant_walker::VariantWalker,
    variant_walker_base::VariantWalkerBase,
};
use jni::JNIEnv;

pub(crate) trait MultiplePassVariantWalker: VariantWalker {
    fn numberOfPasses(&self) -> i32;
    fn startPass(&mut self, n: i32);
    fn afterNthPass(&mut self, env: &mut JNIEnv, n: i32) -> HtsResult<()>;
    fn readFilterSummary(&self) -> &str;
}

pub(crate) fn traverse<W: MultiplePassVariantWalker>(
    walker: &mut W,
    env: &mut JNIEnv,
    owner: &str,
    mut traverseVariants: impl FnMut(&mut JNIEnv, &mut W, &VariantWalkerBase) -> HtsResult<()>,
) -> HtsResult<()> {
    let pipeline = VariantWalkerBase::new(walker);
    for n in 0..walker.numberOfPasses() {
        toolInfo(
            env,
            owner,
            &format!("Starting pass {n} through the variants"),
        )?;
        walker.startPass(n);
        traverseVariants(env, walker, &pipeline)?;
        toolInfo(
            env,
            owner,
            &format!("Finished pass {n} through the variants"),
        )?;
        walker.afterNthPass(env, n)?;
    }
    toolInfo(env, owner, &pipeline.variant_filter_summary())?;
    toolInfo(env, owner, walker.readFilterSummary())
}
