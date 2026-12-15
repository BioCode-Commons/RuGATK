//! Annotation of an HC event while read likelihoods still use the untrimmed alleles.
#![allow(non_snake_case)]

use crate::{
    assembly_based_caller_utils::EXT_COLLAPSED_TAG,
    gatk_variant_context_utils::reverseTrimAlleles,
    instance_method::invoke,
    reference_context::ReferenceContext,
    reference_memory_source::ReferenceMemorySource,
    reference_types::{text, Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases::ReferenceBases,
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

/// The annotation closure captures the tracker, read likelihoods and optional
/// pre-filtering haplotype likelihoods for this event. It runs before any
/// reverse trimming so its likelihood keys still match the original alleles.
#[allow(clippy::too_many_arguments)]
pub fn makeAnnotatedCall<'j>(
    env: &mut JNIEnv<'j>,
    reference: &JByteArray,
    refLoc: &SimpleInterval,
    header: &JObject,
    mergedVC: &JObject,
    mergedAllelesListSizeBeforePossibleTrimming: i32,
    call: &JObject,
    annotateContext: impl FnOnce(
        &mut JNIEnv<'j>,
        &JObject,
        &mut ReferenceContext<'_, 'j>,
    ) -> HtsResult<JObject<'j>>,
) -> HtsResult<JObject<'j>> {
    let locus = env.with_local_frame(8, |env| -> HtsResult<SimpleInterval> {
        let name = text(env, mergedVC, "getContig")?;
        let start = invoke!(env, mergedVC, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, mergedVC, "getEnd", "()I", &[])?.i()?;
        SimpleInterval::new(Some(&name), start, end)
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
    })?;
    let dictionary = invoke!(
        env,
        header,
        "getSequenceDictionary",
        "()Lhtsjdk/samtools/SAMSequenceDictionary;",
        &[]
    )?
    .l()?;
    let dictionary = env.auto_local(dictionary);
    let bases = ReferenceBases::new(env, reference, refLoc.clone())?;
    let mut data = ReferenceMemorySource::new(env, bases, &dictionary)?;
    let mut context =
        ReferenceContext::withWindow(env, Some(&mut data), Some(locus), Some(refLoc))?;
    let untrimmedResult = annotateContext(env, call, &mut context)?;
    let key = env.new_string(EXT_COLLAPSED_TAG)?;
    let key = env.auto_local(key);
    let collapsed = invoke!(
        env,
        mergedVC,
        "getAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[(&*key).into()]
    )?
    .l()?;
    let collapsed = env.auto_local(collapsed);
    if !collapsed.is_null() {
        let info = invoke!(
            env,
            &untrimmedResult,
            "getCommonInfo",
            "()Lhtsjdk/variant/variantcontext/CommonInfo;",
            &[]
        )?
        .l()?;
        let info = env.auto_local(info);
        invoke!(
            env,
            &*info,
            "putAttribute",
            "(Ljava/lang/String;Ljava/lang/Object;)V",
            &[(&*key).into(), (&*collapsed).into()]
        )?;
    }
    let alleles = invoke!(
        env,
        &untrimmedResult,
        "getAlleles",
        "()Ljava/util/List;",
        &[]
    )?
    .l()?;
    let alleles = env.auto_local(alleles);
    if invoke!(env, &*alleles, "size", "()I", &[])?.i()?
        == mergedAllelesListSizeBeforePossibleTrimming
    {
        Ok(untrimmedResult)
    } else {
        let untrimmedResult = env.auto_local(untrimmedResult);
        Ok(reverseTrimAlleles(env, &untrimmedResult)?)
    }
}
