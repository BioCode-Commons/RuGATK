//! RMSMappingQuality's raw sum-of-squares and read-count reduction.
#![allow(non_snake_case)]
use crate::{allele_subsetting_utils::MappingError, instance_method::invoke};
use jni::{
    errors::Error,
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};

fn bad_input(message: String) -> MappingError {
    MappingError::Java(format!(
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput: {message}"
    ))
}
fn parseRawDataString(env: &mut JNIEnv, raw: &JObject) -> Result<[i64; 2], MappingError> {
    let s = invoke!(env, raw, "trim", "()Ljava/lang/String;", &[])?.l()?;
    let brackets = env.new_string("\\[|\\]")?;
    let empty = env.new_string("")?;
    let clean = invoke!(
        env,
        s,
        "replaceAll",
        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[(&brackets).into(), (&empty).into()]
    )?
    .l()?;
    let delim = env.new_string(", *")?;
    let fields = JObjectArray::from(
        invoke!(
            env,
            clean,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&delim).into()]
        )?
        .l()?,
    );
    let n = env.get_array_length(&fields)?;
    if n != 2 {
        return Err(bad_input(format!(
            "Raw value for annotation has {n} values, expected 2"
        )));
    }
    let mut pair = [0; 2];
    for (i, x) in pair.iter_mut().enumerate() {
        let s = env.get_object_array_element(&fields, i as i32)?;
        *x = match env.call_static_method(
            "java/lang/Long",
            "parseLong",
            "(Ljava/lang/String;)J",
            &[(&s).into()],
        ) {
            Ok(v) => v.j()?,
            Err(Error::JavaException) => {
                let ex = env.exception_occurred()?;
                env.exception_clear()?;
                if !env.is_instance_of(&ex, "java/lang/NumberFormatException")? {
                    env.throw(ex)?;
                    return Err(Error::JavaException.into());
                }
                let raw: String = env.get_string(<&JString>::from(raw))?.into();
                return Err(bad_input(format!(
                    "malformed {} annotation: {raw}",
                    crate::gatk_vcf_constants::RAW_MAPPING_QUALITY_WITH_DEPTH_KEY
                )));
            }
            Err(e) => return Err(e.into()),
        };
    }
    Ok(pair)
}
/// The caller has already joined getAttributeAsList() values per VC.
pub(crate) fn combineRawData<'j>(
    env: &mut JNIEnv<'j>,
    raw: &JObject,
) -> Result<JObject<'j>, MappingError> {
    let mut totals = [0i64; 2];
    for i in 0..invoke!(env, raw, "size", "()I", &[])?.i()? {
        let pair = env.with_local_frame(16, |env| {
            let entry = invoke!(env, raw, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            parseRawDataString(env, &entry)
        })?;
        for (sum, value) in totals.iter_mut().zip(pair) {
            *sum = sum.wrapping_add(value)
        }
    }
    let fmt = env.new_string("%d,%d")?;
    let args = env.new_object_array(2, "java/lang/Object", JObject::null())?;
    for (i, value) in totals.into_iter().enumerate() {
        let boxed = env
            .call_static_method(
                "java/lang/Long",
                "valueOf",
                "(J)Ljava/lang/Long;",
                &[value.into()],
            )?
            .l()?;
        env.set_object_array_element(&args, i as i32, boxed)?;
    }
    Ok(env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&args).into()],
        )?
        .l()?)
}

use crate::{
    annotation_values::string_key,
    gatk_vcf_constants::{
        MAPPING_QUALITY_DEPTH_DEPRECATED, MIN_DP_FORMAT_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
        RAW_RMS_MAPPING_QUALITY_DEPRECATED,
    },
    reference_types::{Failure, HtsResult},
};
use std::sync::atomic::{AtomicBool, Ordering};
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.RMSMappingQuality";
const BAD_INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadInput";

fn badInput(message: &str, line: i32) -> Failure {
    Failure(2, format!("Bad input: {message}")).with_java_trace(
        BAD_INPUT,
        &[crate::java_stack_trace::Site::new(
            OWNER,
            "finalizeRawData",
            "RMSMappingQuality.java",
            line,
        )],
    )
}

fn warn(env: &mut JNIEnv, message: &str) -> HtsResult<()> {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if !WARNED.swap(true, Ordering::Relaxed) {
        crate::logging_utils::log(env, OWNER, "warn", message)?;
    }
    Ok(())
}

pub(crate) fn has(env: &mut JNIEnv, vc: &JObject, key: &JObject) -> HtsResult<bool> {
    Ok(invoke!(
        env,
        vc,
        "hasAttribute",
        "(Ljava/lang/String;)Z",
        &[key.into()]
    )?
    .z()?)
}

pub(crate) fn rawString<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    key: &JObject,
) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        vc,
        "getAttributeAsString",
        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[key.into(), (&JObject::null()).into()]
    )?
    .l()?)
}

/// Legacy RAW_MQ only: no RAW_MQandDP tuple or read likelihoods are available.
fn getNumOfReads(env: &mut JNIEnv, vc: &JObject) -> HtsResult<i64> {
    let dp = string_key(env, "DP")?;
    if !has(env, vc, &dp)? {
        return Ok(-1);
    }
    let mut reads = crate::variant_context_getters::getAttributeAsLong(env, vc, &dp, -1)?;
    if invoke!(env, vc, "hasGenotypes", "()Z", &[])?.z()? {
        let min = string_key(env, MIN_DP_FORMAT_KEY)?;
        let gs = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let it = invoke!(env, &gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let gt = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let gt = env.auto_local(gt);
            if invoke!(env, &*gt, "isHomRef", "()Z", &[])?.z()? {
                if invoke!(
                    env,
                    &*gt,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&min).into()]
                )?
                .z()?
                {
                    let attr = invoke!(
                        env,
                        &*gt,
                        "getExtendedAttribute",
                        "(Ljava/lang/String;)Ljava/lang/Object;",
                        &[(&min).into()]
                    )?
                    .l()?;
                    let attr = env.auto_local(attr);
                    let s = invoke!(env, &*attr, "toString", "()Ljava/lang/String;", &[])?.l()?;
                    let s = env.auto_local(s);
                    reads = reads.wrapping_sub(
                        env.call_static_method(
                            "java/lang/Long",
                            "parseLong",
                            "(Ljava/lang/String;)J",
                            &[(&*s).into()],
                        )?
                        .j()?,
                    );
                } else if invoke!(env, &*gt, "hasDP", "()Z", &[])?.z()? {
                    reads = reads
                        .wrapping_sub(i64::from(invoke!(env, &*gt, "getDP", "()I", &[])?.i()?));
                }
            }
        }
    }
    Ok(if reads <= 0 { -1 } else { reads })
}

fn legacyTuple<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    key: &JObject,
    allow: bool,
) -> HtsResult<JObject<'j>> {
    if !allow {
        return Err(badInput(concat!("Presence of '-RAW_MQ' annotation is detected. This GATK version expects key RAW_MQandDP with a tuple of sum of squared MQ values and total reads over variant ",
 "genotypes as the value. This could indicate that the provided input was produced with an older version of GATK. ",
 "Use the argument '--allow-old-rms-mapping-quality-annotation-data' to override and attempt the deprecated MQ calculation. There ",
 "may be differences in how newer GATK versions calculate DP and MQ that may result in worse MQ results. Use at your own risk."),151));
    }
    let raw = rawString(env, vc, key)?;
    let mqdp = string_key(env, MAPPING_QUALITY_DEPTH_DEPRECATED)?;
    let depth = if has(env, vc, &mqdp)? {
        warn(env,"Presence of MQ_DP key indicates that this tool may be running on an older output of ReblockGVCF that may not have compatible annotations with this GATK version. Attempting to reformat MQ data.")?;
        let s = rawString(env, vc, &mqdp)?;
        if s.is_null() {
            return Err(badInput("MQ annotation data is not properly formatted. This version expects a long tuple of sum of squared MQ values and total reads over variant genotypes.",165));
        }
        let value = env.get_string(<&JString>::from(&s))?;
        String::from(value)
    } else {
        warn(env,"MQ annotation data is not properly formatted. This GATK version expects key RAW_MQandDP with a tuple of sum of squared MQ values and total reads over variant genotypes as the value. Attempting to use deprecated MQ calculation.")?;
        getNumOfReads(env, vc)?.to_string()
    };
    let value = env
        .call_static_method(
            "java/lang/Double",
            "parseDouble",
            "(Ljava/lang/String;)D",
            &[(&raw).into()],
        )?
        .d()?;
    let squares = env
        .call_static_method("java/lang/Math", "round", "(D)J", &[value.into()])?
        .j()?;
    Ok(env.new_string(format!("{squares},{depth}"))?.into())
}

pub fn rawTuple(
    env: &mut JNIEnv,
    vc: &JObject,
    allowOlderRawKeyValues: bool,
) -> HtsResult<Option<[i64; 2]>> {
    env.with_local_frame(32, |env| {
        let key = string_key(env, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY)?;
        let raw = if has(env, vc, &key)? {
            rawString(env, vc, &key)?
        } else {
            let old = string_key(env, RAW_RMS_MAPPING_QUALITY_DEPRECATED)?;
            if !has(env, vc, &old)? {
                return Ok(None);
            }
            legacyTuple(env, vc, &old, allowOlderRawKeyValues)?
        };
        if raw.is_null() {
            return Ok(None);
        }
        parseRawDataString(env, &raw)
            .map(Some)
            .map_err(|e| match e {
                MappingError::Jni(e) => e.into(),
                MappingError::Java(msg) => match msg
                    .strip_prefix(BAD_INPUT)
                    .and_then(|s| s.strip_prefix(": "))
                {
                    Some(m) => badInput(m, 186),
                    None => Failure(3, msg),
                },
                MappingError::UserException(msg) => Failure(2, msg),
                MappingError::BadInput(failure) => failure,
            })
    })
}

pub fn rms(env: &mut JNIEnv, squares: f64, depth: i64) -> HtsResult<f64> {
    Ok(crate::natural_log_utils::unary(
        env,
        "sqrt",
        squares / depth as f64,
    )?)
}

pub fn finalizeRawData<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    allowOlderRawKeyValues: bool,
) -> HtsResult<JObject<'j>> {
    match rawTuple(env, vc, allowOlderRawKeyValues)? {
        Some([squares, depth]) => {
            let value = rms(env, squares as f64, depth)?;
            crate::annotation_utils::formatInfoResult(env, "MQ", value, "%.2f")
        }
        None => Ok(env.new_object("java/util/HashMap", "()V", &[])?),
    }
}

/// GenotypeGVCFs has no read likelihoods.
pub(crate) fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    Ok(env.new_object("java/util/HashMap", "()V", &[])?)
}
pub(crate) fn annotateRawData<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    Ok(crate::annotation_values::empty_map(env)?)
}
