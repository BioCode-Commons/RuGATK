//! INFO header lines and per-call STR annotations.
#![allow(non_snake_case)]

use crate::{dragstr_params::DragstrParams, instance_method::invoke, reference_types::HtsResult};
use jni::{objects::JObject, JNIEnv};

pub const DRAGSTRINFO_KEY: &str = "DRAGstrInfo";
pub const DRAGSTRPARAMS_KEY: &str = "DRAGstrParams";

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
