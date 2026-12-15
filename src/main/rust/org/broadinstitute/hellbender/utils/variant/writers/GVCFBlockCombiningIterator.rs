//! The upstream constructor accepts defaultPloidy but takes ploidy from each genotype.
use crate::{
    gvcf_block_combiner::GVCFBlockCombiner, push_to_pull_iterator::PushToPullIterator,
    reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};
pub struct GVCFBlockCombiningIterator(PushToPullIterator<GVCFBlockCombiner>);
impl GVCFBlockCombiningIterator {
    pub fn new(
        env: &mut JNIEnv,
        variants: &JObject,
        partitions: &JObject,
        _default_ploidy: i32,
    ) -> HtsResult<Self> {
        let transform = GVCFBlockCombiner::new(env, partitions, false)?;
        Ok(Self(PushToPullIterator::new(env, variants, transform)?))
    }
}
impl std::ops::Deref for GVCFBlockCombiningIterator {
    type Target = PushToPullIterator<GVCFBlockCombiner>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl std::ops::DerefMut for GVCFBlockCombiningIterator {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
