//! Chromosome counts for called genotypes, using the release HTSJDK implementation.
#![allow(non_snake_case)]
use crate::annotation_values::{array_list, empty_map, require_variant};
use jni::{
    errors::Result,
    objects::{JObject, JObjectArray},
    JNIEnv,
};

/// Initial contents of the upstream public String array.
pub const INITIAL_KEY_NAMES: [&str; 3] = ["AN", "AC", "AF"];

pub fn getKeyNames<'a>(env: &mut JNIEnv<'a>, keyNames: &JObjectArray) -> Result<JObject<'a>> {
    array_list(env, keyNames)
}

pub fn annotate<'a>(env: &mut JNIEnv<'a>, variant: &JObject) -> Result<JObject<'a>> {
    require_variant(env, variant)?;
    if !env.call_method(variant, "hasGenotypes", "()Z", &[])?.z()? {
        return empty_map(env);
    }
    let counts = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let founders = env
        .call_static_method(
            "java/util/Collections",
            "emptySet",
            "()Ljava/util/Set;",
            &[],
        )?
        .l()?;
    env.call_static_method(
        "htsjdk/variant/variantcontext/VariantContextUtils", "calculateChromosomeCounts",
        "(Lhtsjdk/variant/variantcontext/VariantContext;Ljava/util/Map;ZLjava/util/Set;)Ljava/util/Map;",
        &[variant.into(), (&counts).into(), true.into(), (&founders).into()],
    )?.l()
}
