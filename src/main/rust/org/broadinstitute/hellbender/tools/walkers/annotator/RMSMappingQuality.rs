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
    parseRawDataStringWith(env, raw, |message, _| bad_input(message))
}

fn parseRawDataStringWith<E: From<Error>>(
    env: &mut JNIEnv,
    raw: &JObject,
    bad_input: impl Fn(String, i32) -> E,
) -> Result<[i64; 2], E> {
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
        return Err(bad_input(
            format!("Raw value for annotation has {n} values, expected 2"),
            308,
        ));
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
                return Err(bad_input(
                    format!(
                        "malformed {} annotation: {raw}",
                        crate::gatk_vcf_constants::RAW_MAPPING_QUALITY_WITH_DEPTH_KEY
                    ),
                    314,
                ));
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
    Ok(makeRawAnnotationString(env, totals)?)
}

fn makeRawAnnotationString<'j>(
    env: &mut JNIEnv<'j>,
    totals: [i64; 2],
) -> jni::errors::Result<JObject<'j>> {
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
    env.call_static_method(
        "java/lang/String",
        "format",
        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
        &[(&fmt).into(), (&args).into()],
    )?
    .l()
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

use crate::per_allele_annotation::Likelihoods;

/// Only sampleEvidence is counted. This includes uninformative reads and
/// reads restored for annotation, but excludes the separate filtered list.
/// The MQ here is GATKRead.getMappingQuality(), after adapter conversion.
fn calculateRawData(likelihoods: &Likelihoods) -> [i64; 2] {
    let mut squareSum = 0i64;
    let mut numReadsUsed = 0i64;
    for sample in likelihoods.samples {
        for read in sample.evidence {
            if read.mapping_quality != crate::quality_utils::MAPPING_QUALITY_UNAVAILABLE {
                let mq = i64::from(read.mapping_quality);
                squareSum = squareSum.wrapping_add(mq * mq);
                numReadsUsed = numReadsUsed.wrapping_add(1);
            }
        }
    }
    [squareSum, numReadsUsed]
}

fn makeFinalizedAnnotationString<'j>(
    env: &mut JNIEnv<'j>,
    [sumOfSquaredMQs, numOfReads]: [i64; 2],
) -> HtsResult<JObject<'j>> {
    let value = rms(env, sumOfSquaredMQs as f64, numOfReads)?;
    formattedValue(env, value)
}

fn formattedValue<'j>(env: &mut JNIEnv<'j>, value: f64) -> HtsResult<JObject<'j>> {
    let boxed = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[value.into()],
        )?
        .l()?;
    Ok(crate::logging_utils::formatJava(env, "%.2f", &[&boxed])?.into())
}

fn evidenceCount(likelihoods: &Likelihoods) -> i32 {
    likelihoods
        .samples
        .iter()
        .fold(0i32, |n, s| n.wrapping_add(s.evidence.len() as i32))
}

pub fn annotateWithLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    likelihoods: Option<&Likelihoods>,
) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    let Some(reads) = likelihoods.filter(|lh| evidenceCount(lh) >= 1) else {
        return Ok(env.new_object("java/util/HashMap", "()V", &[])?);
    };
    env.with_local_frame_returning_local(16, |env| {
        let annotations = env.new_object("java/util/HashMap", "()V", &[])?;
        let value = makeFinalizedAnnotationString(env, calculateRawData(reads))?;
        crate::annotation_values::put(env, &annotations, "MQ", &value)?;
        Ok(annotations)
    })
}

pub fn annotateRawDataWithLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    likelihoods: Option<&Likelihoods>,
) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    let Some(reads) = likelihoods.filter(|lh| evidenceCount(lh) != 0) else {
        return Ok(crate::annotation_values::empty_map(env)?);
    };
    env.with_local_frame_returning_local(16, |env| {
        let annotations = env.new_object("java/util/HashMap", "()V", &[])?;
        let pair = calculateRawData(reads);
        // getAlleles is evaluated by the original call even though the
        // resulting tuple is site-wide and keyed by Allele.NO_CALL.
        invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?;
        let value = makeRawAnnotationString(env, pair)?;
        crate::annotation_values::put(
            env,
            &annotations,
            RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
            &value,
        )?;
        Ok(annotations)
    })
}

/// GenotypeGVCFs has no read likelihoods.
pub(crate) fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    annotateWithLikelihoods(env, vc, None)
}
pub(crate) fn annotateRawData<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    annotateRawDataWithLikelihoods(env, vc, None)
}

fn hasReferenceDepth(env: &mut JNIEnv, gt: &JObject) -> HtsResult<bool> {
    if invoke!(env, gt, "isHomRef", "()Z", &[])?.z()? {
        return Ok(true);
    }
    if !invoke!(env, gt, "isNoCall", "()Z", &[])?.z()?
        || !invoke!(env, gt, "hasPL", "()Z", &[])?.z()?
    {
        return Ok(false);
    }
    let mut pl = |index| -> HtsResult<i32> {
        let values = jni::objects::JIntArray::from(invoke!(env, gt, "getPL", "()[I", &[])?.l()?);
        let mut v = [0];
        env.get_int_array_region(&values, index, &mut v)?;
        Ok(v[0])
    };
    Ok(pl(0)? == 0 && pl(1)? != 0)
}

fn hasSpanningDeletionAllele(env: &mut JNIEnv, gt: &JObject) -> HtsResult<bool> {
    let alleles = invoke!(env, gt, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let it = invoke!(env, &alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
    let deletions = crate::gatk_vcf_constants::SpanningDeletionAlleles::new(env, &class)?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let a = env.auto_local(a);
        if deletions.isSpanningDeletion(env, &a)? {
            return Ok(true);
        }
    }
    Ok(false)
}

fn depthAsInt(env: &mut JNIEnv, vc: &JObject, key: &JObject, default: i32) -> HtsResult<i32> {
    Ok(invoke!(
        env,
        vc,
        "getAttributeAsInt",
        "(Ljava/lang/String;I)I",
        &[key.into(), default.into()]
    )?
    .i()?)
}

/// The one-argument getNumOfReads overload used by finalizeRawMQ.
/// Its int accumulator and no-call/spanning deletion rules differ from the
/// likelihood-aware long overload used by finalizeRawData.
fn getNumOfReadsForRawMQ(env: &mut JNIEnv, vc: &JObject, mqdp: &JObject) -> HtsResult<i32> {
    if has(env, vc, mqdp)? {
        let n = depthAsInt(env, vc, mqdp, 0)?;
        if n > 0 {
            return Ok(n);
        }
    }
    let dp = string_key(env, "DP")?;
    let mut n = depthAsInt(env, vc, &dp, -1)?;
    if invoke!(env, vc, "hasGenotypes", "()Z", &[])?.z()? {
        let gs = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let it = invoke!(env, &gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let min = string_key(env, MIN_DP_FORMAT_KEY)?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let gt = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let gt = env.auto_local(gt);
            let depth = env.with_local_frame(20, |env| -> HtsResult<i32> {
                if !hasReferenceDepth(env, &gt)? && !hasSpanningDeletionAllele(env, &gt)? {
                    return Ok(0);
                }
                if invoke!(
                    env,
                    &gt,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&min).into()]
                )?
                .z()?
                {
                    let raw = invoke!(
                        env,
                        &gt,
                        "getExtendedAttribute",
                        "(Ljava/lang/String;)Ljava/lang/Object;",
                        &[(&min).into()]
                    )?
                    .l()?;
                    let text = invoke!(env, &raw, "toString", "()Ljava/lang/String;", &[])?.l()?;
                    return Ok(env
                        .call_static_method(
                            "java/lang/Integer",
                            "parseInt",
                            "(Ljava/lang/String;)I",
                            &[(&text).into()],
                        )?
                        .i()?);
                }
                if invoke!(env, &gt, "hasDP", "()Z", &[])?.z()? {
                    return Ok(invoke!(env, &gt, "getDP", "()I", &[])?.i()?);
                }
                Ok(0)
            })?;
            n = n.wrapping_sub(depth);
        }
    }
    Ok(if n > 0 { n } else { -1 })
}

fn badRawMQ(message: &str, method: &'static str, line: i32, caller: i32) -> Failure {
    use crate::java_stack_trace::Site;
    Failure(2, format!("Bad input: {message}")).with_java_trace(
        BAD_INPUT,
        &[
            Site::new(OWNER, method, "RMSMappingQuality.java", line),
            Site::new(OWNER, "finalizeRawMQ", "RMSMappingQuality.java", caller),
        ],
    )
}

fn parseDeprecatedRawDataString(env: &mut JNIEnv, raw: &JObject) -> HtsResult<f64> {
    if raw.is_null() {
        return crate::annotation_trace::null_error(
            env,
            r#"Cannot invoke "String.split(String)" because "rawDataString" is null"#,
        )
        .map_err(Into::into);
    }
    let sep = env.new_string(",")?;
    let values = JObjectArray::from(
        invoke!(
            env,
            raw,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&sep).into()]
        )?
        .l()?,
    );
    let field = env.get_object_array_element(&values, 0)?;
    match env.call_static_method(
        "java/lang/Double",
        "parseDouble",
        "(Ljava/lang/String;)D",
        &[(&field).into()],
    ) {
        Ok(v) => Ok(v.d()?),
        Err(Error::JavaException) => {
            let ex = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&ex, "java/lang/NumberFormatException")? {
                env.throw(ex)?;
                return Err(Error::JavaException.into());
            }
            let value: String = env.get_string(<&JString>::from(raw))?.into();
            Err(badRawMQ(
                &format!("malformed RAW_MQ annotation: {value}"),
                "parseDeprecatedRawDataString",
                329,
                269,
            ))
        }
        Err(e) => Err(e.into()),
    }
}

/// HC's non-ERC finalization returns the original context when no raw key
/// applies. The deprecated branch uses a double numerator without rounding.
pub fn finalizeRawMQ<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(48, |env| finalizeRawMQInFrame(env, vc))
}

fn finalizeRawMQInFrame<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    let key = string_key(env, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY)?;
    let raw = rawString(env, vc, &key)?;
    let value = if raw.is_null() {
        let mqdp = string_key(env, MAPPING_QUALITY_DEPTH_DEPRECATED)?;
        // The first absence check returns early. Upstream checks the key
        // again before evaluating getNumOfReads as the default argument.
        if !has(env, vc, &mqdp)? {
            return Ok(env.new_local_ref(vc)?);
        }
        if !has(env, vc, &mqdp)? {
            return Ok(env.new_local_ref(vc)?);
        }
        let fallback = getNumOfReadsForRawMQ(env, vc, &mqdp)?;
        let depth = depthAsInt(env, vc, &mqdp, fallback)?;
        let deprecated = string_key(env, RAW_RMS_MAPPING_QUALITY_DEPRECATED)?;
        let old = rawString(env, vc, &deprecated)?;
        let squares = parseDeprecatedRawDataString(env, &old)?;
        let v = rms(env, squares, i64::from(depth))?;
        Some(formattedValue(env, v)?)
    } else {
        let pair = parseRawDataStringWith(env, &raw, |msg, line| {
            badRawMQ(&msg, "parseRawDataString", line, 280)
        })?;
        if pair[1] > 0 {
            Some(makeFinalizedAnnotationString(env, pair)?)
        } else {
            None
        }
    };
    let builder = env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )?;
    let deprecated = string_key(env, RAW_RMS_MAPPING_QUALITY_DEPRECATED)?;
    invoke!(
        env,
        &builder,
        "rmAttribute",
        "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&deprecated).into()]
    )?;
    let keys = env
        .call_static_method(
            "java/util/Collections",
            "singletonList",
            "(Ljava/lang/Object;)Ljava/util/List;",
            &[(&key).into()],
        )?
        .l()?;
    invoke!(
        env,
        &builder,
        "rmAttributes",
        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&keys).into()]
    )?;
    if let Some(value) = value {
        let mq = string_key(env, "MQ")?;
        invoke!(env,&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&mq).into(),(&value).into()])?;
    }
    Ok(invoke!(
        env,
        &builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}
