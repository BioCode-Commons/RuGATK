//! Exact, case-sensitive matching of semicolon-delimited HTSJDK variant IDs.
use crate::{
    counting_variant_filter::NamedVariantFilter,
    variant_filter::{require_argument, VariantFilter},
};
use jni::{
    errors::Result,
    objects::{GlobalRef, JObject, JObjectArray},
    JNIEnv,
};

pub struct VariantIDsVariantFilter {
    include_ids: GlobalRef,
}

impl VariantIDsVariantFilter {
    /// GATK copies the caller's IDs into a fresh LinkedHashSet.
    pub fn new(env: &mut JNIEnv, keep_ids: &JObject) -> Result<Self> {
        let ids = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
        let ids = env.auto_local(ids);
        require_argument(env, keep_ids)?;
        env.call_method(
            &ids,
            "addAll",
            "(Ljava/util/Collection;)Z",
            &[keep_ids.into()],
        )?;
        Ok(Self {
            include_ids: env.new_global_ref(&ids)?,
        })
    }
}

impl VariantFilter for VariantIDsVariantFilter {
    fn test(&self, env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
        if vc.is_null() {
            env.throw_new("java/lang/NullPointerException",
                r#"Cannot invoke "htsjdk.variant.variantcontext.VariantContext.getID()" because "vc" is null"#)?;
            return Err(jni::errors::Error::JavaException);
        }
        env.with_local_frame(8, |env| {
            let id = env
                .call_method(vc, "getID", "()Ljava/lang/String;", &[])?
                .l()?;
            let separator = env.new_string(";")?;
            let ids = JObjectArray::from(
                env.call_method(
                    id,
                    "split",
                    "(Ljava/lang/String;)[Ljava/lang/String;",
                    &[(&separator).into()],
                )?
                .l()?,
            );
            for i in 0..env.get_array_length(&ids)? {
                let token = env.get_object_array_element(&ids, i)?;
                let token = env.auto_local(token);
                if env
                    .call_method(
                        &self.include_ids,
                        "contains",
                        "(Ljava/lang/Object;)Z",
                        &[(&*token).into()],
                    )?
                    .z()?
                {
                    return Ok(true);
                }
            }
            Ok(false)
        })
    }
}

impl From<VariantIDsVariantFilter> for NamedVariantFilter {
    fn from(filter: VariantIDsVariantFilter) -> Self {
        Self::Custom("VariantIDsVariantFilter".into(), std::rc::Rc::new(filter))
    }
}
