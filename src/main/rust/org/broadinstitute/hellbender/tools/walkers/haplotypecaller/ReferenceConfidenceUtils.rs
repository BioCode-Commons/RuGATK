//! Original HTSJDK builder and Commons Collections 4 allele order for GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, reference_types::HtsResult};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn nonRefAllele<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NON_REF_ALLELE",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?)
}
pub fn addNonRefSymbolicAllele<'j>(
    env: &mut JNIEnv<'j>,
    mergedVC: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(16, |env| {
        let current = invoke!(env, mergedVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let symbolic = nonRefAllele(env)?;
        let array = env.new_object_array(1, "htsjdk/variant/variantcontext/Allele", &symbolic)?;
        let symbolicList = env
            .call_static_method(
                "java/util/Arrays",
                "asList",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&array).into()],
            )?
            .l()?;
        let alleleList = env
            .call_static_method(
                "org/apache/commons/collections4/ListUtils",
                "union",
                "(Ljava/util/List;Ljava/util/List;)Ljava/util/List;",
                &[(&current).into(), (&symbolicList).into()],
            )?
            .l()?;
        let builder = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[mergedVC.into()],
        )?;
        let updated = invoke!(
            env,
            builder,
            "alleles",
            "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&alleleList).into()]
        )?
        .l()?;
        Ok(invoke!(
            env,
            updated,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?)
    })
}
