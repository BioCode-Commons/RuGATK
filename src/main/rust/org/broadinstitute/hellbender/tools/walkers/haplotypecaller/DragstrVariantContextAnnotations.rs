//! INFO header lines and per-call STR annotations.
#![allow(non_snake_case)]

#[cfg(feature = "htsjdk-jni")]
use crate::instance_method::invoke;
use crate::{dragstr_params::DragstrParams, failure::HtsResult};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

pub const DRAGSTRINFO_KEY: &str = "DRAGstrInfo";
pub const DRAGSTRPARAMS_KEY: &str = "DRAGstrParams";

#[cfg(feature = "htsjdk-jni")]
pub fn vcfHeaderLines<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(16, |env| {
        let class = env.find_class("htsjdk/variant/vcf/VCFInfoHeaderLine")?;
        let lines = env.new_object_array(2, &class, JObject::null())?;
        let lineType = env.find_class("htsjdk/variant/vcf/VCFHeaderLineType")?;
        for (index, (name, count, kind, description)) in [
            (
                DRAGSTRINFO_KEY,
                2,
                "Integer",
                "Indicates the period and repeat count",
            ),
            (
                DRAGSTRPARAMS_KEY,
                3,
                "Float",
                "Parameters used (GOP, GCP, API)",
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let key = env.new_string(name)?;
            let desc = env.new_string(description)?;
            let ty = env
                .get_static_field(&lineType, kind, "Lhtsjdk/variant/vcf/VCFHeaderLineType;")?
                .l()?;
            let line = env.new_object(
                &class,
                "(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",
                &[(&key).into(), count.into(), (&ty).into(), (&desc).into()],
            )?;
            env.set_object_array_element(&lines, index as i32, line)?;
        }
        Ok(env
            .call_static_method(
                "org/aeonbits/owner/util/Collections",
                "list",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&lines).into()],
            )?
            .l()?)
    })
}

#[cfg(feature = "htsjdk-jni")]
pub fn annotateVariantContextWithDragstrParametersUsed<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    dragstrParams: &DragstrParams,
    period: i32,
    repeats: i32,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(32, |env| {
        let builder = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[vc.into()],
        )?;
        let values = [
            dragstrParams.gop(period, repeats)?,
            dragstrParams.gcp(period, repeats)?,
            dragstrParams.api(period, repeats)?,
        ];
        let info = env.new_int_array(2)?;
        env.set_int_array_region(&info, 0, &[period, repeats])?;
        attribute(env, &builder, DRAGSTRINFO_KEY, &info)?;

        // GATK stores String[] even though the VCF declares these as Float.
        // Preserve the JDK formatter's rounding and default format locale.
        let format = env.new_string("%.1f")?;
        let params = env.new_object_array(3, "java/lang/String", JObject::null())?;
        let args = env.new_object_array(1, "java/lang/Object", JObject::null())?;
        for (i, v) in values.into_iter().enumerate() {
            let number = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[v.into()],
                )?
                .l()?;
            env.set_object_array_element(&args, 0, number)?;
            let value = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&format).into(), (&args).into()],
                )?
                .l()?;
            env.set_object_array_element(&params, i as i32, value)?;
        }
        attribute(env, &builder, DRAGSTRPARAMS_KEY, &params)?;
        Ok(invoke!(
            env,
            &builder,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?)
    })
}

#[cfg(feature = "htsjdk-jni")]
fn attribute(env: &mut JNIEnv, builder: &JObject, key: &str, value: &JObject) -> HtsResult<()> {
    let key = env.new_string(key)?;
    invoke!(
        env,
        builder,
        "attribute",
        "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&key).into(), value.into()]
    )?;
    Ok(())
}

#[cfg(feature = "jvm-free")]
use crate::{annotation_utils_native::formatDecimals, failure::Failure};
#[cfg(feature = "jvm-free")]
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantAttribute, VariantBoxedArray, VariantContext, VariantContextBuilder,
        VariantContextWithBoxedArrays,
    },
    vcf::{VCFHeaderLineType, VCFInfoHeaderLine, VCFMetadataLine},
};

#[cfg(feature = "jvm-free")]
fn error(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

#[cfg(feature = "jvm-free")]
pub fn vcfHeaderLines() -> HtsResult<Vec<VCFMetadataLine>> {
    Ok(vec![
        VCFInfoHeaderLine::new(
            DRAGSTRINFO_KEY,
            2,
            VCFHeaderLineType::Integer,
            "Indicates the period and repeat count",
        )
        .map_err(error)?
        .into(),
        VCFInfoHeaderLine::new(
            DRAGSTRPARAMS_KEY,
            3,
            VCFHeaderLineType::Float,
            "Parameters used (GOP, GCP, API)",
        )
        .map_err(error)?
        .into(),
    ])
}

#[cfg(feature = "jvm-free")]
fn parameters(params: &DragstrParams, period: i32, repeats: i32) -> HtsResult<[String; 3]> {
    let values = [
        params.gop(period, repeats)?,
        params.gcp(period, repeats)?,
        params.api(period, repeats)?,
    ];
    Ok(values.map(formatDecimals::<1>))
}

/// Preserve the upstream int[] and String[] INFO types for callers that
/// inspect boxed array identity, even though the second header type is Float.
#[cfg(feature = "jvm-free")]
pub fn annotateVariantContextWithDragstrParametersUsed(
    vc: &VariantContext,
    dragstrParams: &DragstrParams,
    period: i32,
    repeats: i32,
) -> HtsResult<VariantContextWithBoxedArrays> {
    let values = parameters(dragstrParams, period, repeats)?;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.attribute(
        DRAGSTRINFO_KEY,
        VariantAttribute::Integers(vec![period, repeats]),
    );
    let context = builder.makeOwned().map_err(error)?;
    context
        .withBoxedArrays([(
            DRAGSTRPARAMS_KEY,
            VariantBoxedArray::strings(values.map(Some)),
        )])
        .map_err(error)
}

/// For immediate VCF serialization only. The ordinary encoder consumes an
/// immutable snapshot of strings, not a Java boxed array view.
#[cfg(feature = "jvm-free")]
pub fn annotateForVCF(
    vc: &VariantContext,
    dragstrParams: &DragstrParams,
    period: i32,
    repeats: i32,
) -> HtsResult<VariantContext> {
    let values = parameters(dragstrParams, period, repeats)?;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.attribute(
        DRAGSTRINFO_KEY,
        VariantAttribute::Integers(vec![period, repeats]),
    );
    builder.attribute(
        DRAGSTRPARAMS_KEY,
        VariantAttribute::List(values.into_iter().map(VariantAttribute::String).collect()),
    );
    builder.makeOwned().map_err(error)
}
