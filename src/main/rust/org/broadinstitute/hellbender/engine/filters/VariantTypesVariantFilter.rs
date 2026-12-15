//! HTSJDK type membership, optionally ignoring the symbolic NON_REF allele.
use crate::{
    counting_variant_filter::NamedVariantFilter,
    variant_filter::{require_argument, VariantFilter},
};
use jni::{
    errors::Result,
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub struct VariantTypesVariantFilter {
    sample_types: GlobalRef,
    ignore_non_ref: bool,
}

impl VariantTypesVariantFilter {
    pub fn new(env: &mut JNIEnv, include_types: &JObject) -> Result<Self> {
        Self::with_ignore_non_ref(env, include_types, false)
    }

    /// Retain the caller's set. Changes after construction affect later tests.
    pub fn with_ignore_non_ref(
        env: &mut JNIEnv,
        include_types: &JObject,
        ignore_non_ref: bool,
    ) -> Result<Self> {
        require_argument(env, include_types)?;
        Ok(Self {
            sample_types: env.new_global_ref(include_types)?,
            ignore_non_ref,
        })
    }
}

impl VariantFilter for VariantTypesVariantFilter {
    fn test(&self, env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
        if vc.is_null() {
            env.throw_new("java/lang/NullPointerException",
                r#"Cannot invoke "htsjdk.variant.variantcontext.VariantContext.getType(boolean)" because "vc" is null"#)?;
            return Err(jni::errors::Error::JavaException);
        }
        let ty = env
            .call_method(
                vc,
                "getType",
                "(Z)Lhtsjdk/variant/variantcontext/VariantContext$Type;",
                &[self.ignore_non_ref.into()],
            )?
            .l()?;
        let ty = env.auto_local(ty);
        env.call_method(
            &self.sample_types,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[(&*ty).into()],
        )?
        .z()
    }
}

impl From<VariantTypesVariantFilter> for NamedVariantFilter {
    fn from(filter: VariantTypesVariantFilter) -> Self {
        Self::Custom("VariantTypesVariantFilter".into(), std::rc::Rc::new(filter))
    }
}
