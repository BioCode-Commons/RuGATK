//! VariantWalkerBase's pre-transform, filter and post-transform traversal order.
#![allow(non_snake_case)]
use crate::{
    counting_variant_filter::CountingVariantFilter, variant_filter_library::ALLOW_ALL_VARIANTS,
    variant_transformer::VariantTransformer, variant_walker::VariantWalker,
};
use jni::{errors::Result, objects::JObject, JNIEnv};
pub(crate) struct VariantWalkerBase {
    preTransformer: VariantTransformer,
    filter: CountingVariantFilter,
    postTransformer: VariantTransformer,
}
pub(crate) fn makeVariantFilter() -> CountingVariantFilter {
    CountingVariantFilter::new(ALLOW_ALL_VARIANTS)
}
impl VariantWalkerBase {
    pub(crate) fn new(walker: &impl VariantWalker) -> Self {
        Self {
            filter: walker.makeVariantFilter(),
            preTransformer: walker.makePreVariantFilterTransformer(),
            postTransformer: walker.makePostVariantFilterTransformer(),
        }
    }
    pub(crate) fn preserves_record(&self) -> bool {
        matches!(self.preTransformer, VariantTransformer::Identity)
            && matches!(self.postTransformer, VariantTransformer::Identity)
    }
    pub(crate) fn getTransformedVariantStream<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        record: JObject<'j>,
    ) -> Result<Option<JObject<'j>>> {
        let variant = self.preTransformer.apply(env, record)?;
        if !self.filter.test(env, &variant)? {
            return Ok(None);
        }
        self.postTransformer.apply(env, variant).map(Some)
    }
}
