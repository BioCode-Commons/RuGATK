//! Encoding used by the allele-specific INFO fields in GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{
    objects::{JObjectArray, JString},
    JNIEnv,
};
const ALLELE_SPECIFIC_RAW_DELIM: &str = "|";
const ALLELE_SPECIFIC_REDUCED_DELIM: &str = ",";
fn decode(env: &mut JNIEnv, value: &str, delimiter: &str) -> HtsResult<Vec<String>> {
    let cleaned = env.new_string(value.replace(['[', ']'], ""))?;
    let delimiter = env.new_string(delimiter)?;
    let values = JObjectArray::from(
        env.call_static_method(
            "org/apache/commons/lang3/StringUtils",
            "splitByWholeSeparatorPreserveAllTokens",
            "(Ljava/lang/String;Ljava/lang/String;)[Ljava/lang/String;",
            &[(&cleaned).into(), (&delimiter).into()],
        )?
        .l()?,
    );
    let n = env.get_array_length(&values)?;
    (0..n)
        .map(|i| {
            env.with_local_frame(3, |env| {
                let s = JString::from(env.get_object_array_element(&values, i)?);
                let v: String = env.get_string(&s)?.into();
                Ok(v)
            })
        })
        .collect()
}
pub(crate) fn decodeAnyASListWithRawDelim(env: &mut JNIEnv, s: &str) -> HtsResult<Vec<String>> {
    decode(env, s, ALLELE_SPECIFIC_RAW_DELIM)
}
pub(crate) fn decodeAnyASList(env: &mut JNIEnv, s: &str) -> HtsResult<Vec<String>> {
    decode(env, s, ALLELE_SPECIFIC_REDUCED_DELIM)
}
pub(crate) fn encodeStringList(values: &[String]) -> String {
    values.join(ALLELE_SPECIFIC_REDUCED_DELIM)
}
pub(crate) fn encodeAnyASListWithRawDelim(values: &[String]) -> String {
    values
        .join(ALLELE_SPECIFIC_RAW_DELIM)
        .replace(['[', ']'], "")
}

/// The pinned OneShotLogger passes a java.util.function.Supplier to
/// Log4j.warn(Object). Log4j only renders its identity, never evaluating
/// the supplied value or decoding the genotype to build a message.
pub(crate) fn warnMissingLikelihoods(
    env: &mut JNIEnv,
    vc: &jni::objects::JObject,
    owner: &str,
    warned: &std::sync::atomic::AtomicBool,
) -> HtsResult<()> {
    use std::sync::atomic::Ordering;
    if warned.load(Ordering::Relaxed) {
        return Ok(());
    }
    env.with_local_frame(32, |env| -> HtsResult<()> {
        let logger = crate::logging_utils::getLogger(env, owner)?;
        if env.call_method(&logger, "isWarnEnabled", "()Z", &[])?.z()? {
            // Link the method reference against the available HTSJDK class.
            // The logger keeps its original annotation name. The JVM assigns
            // the supplier its own implementation class and identity.
            let class = "htsjdk/variant/variantcontext/VariantContext";
            let supplier = crate::reference_types::MethodReference {
                owner: class,
                name: "toString",
                method: "()Ljava/lang/String;",
                sam: "get",
                factory:
                    "(Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/function/Supplier;",
                erased: "()Ljava/lang/Object;",
                typed: "()Ljava/lang/String;",
            }
            .link(env, class, Some(vc))?;
            env.call_method(
                &logger,
                "warn",
                "(Ljava/lang/Object;)V",
                &[(&supplier).into()],
            )?;
        }
        Ok(())
    })?;
    warned.store(true, Ordering::Relaxed);
    Ok(())
}

/// Both diploid INFO annotators emit a String using the JVM's format locale.
pub(crate) fn formatDiploidResult<'j>(
    env: &mut JNIEnv<'j>,
    key: &str,
    value: f64,
) -> HtsResult<jni::objects::JObject<'j>> {
    formatInfoResult(env, key, value, "%.4f")
}

pub(crate) fn formatInfoResult<'j>(
    env: &mut JNIEnv<'j>,
    key: &str,
    value: f64,
    pattern: &str,
) -> HtsResult<jni::objects::JObject<'j>> {
    let key = crate::annotation_values::string_key(env, key)?;
    let boxed = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[value.into()],
        )?
        .l()?;
    let args = env.new_object_array(1, "java/lang/Object", &boxed)?;
    let fmt = env.new_string(pattern)?;
    let value = env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&args).into()],
        )?
        .l()?;
    Ok(env
        .call_static_method(
            "java/util/Collections",
            "singletonMap",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
            &[(&key).into(), (&value).into()],
        )?
        .l()?)
}

/// Format each element with the current Java locale before joining. In
/// particular, NaN handling and rounding follow java.util.Formatter.
pub fn encodeValueList<'j>(
    env: &mut JNIEnv<'j>,
    values: &[f64],
    precisionFormat: &str,
) -> HtsResult<JString<'j>> {
    let pattern = env.new_string(precisionFormat)?;
    let out = env.new_object_array(
        values.len() as i32,
        "java/lang/String",
        jni::objects::JObject::null(),
    )?;
    for (i, &x) in values.iter().enumerate() {
        env.with_local_frame(6, |env| -> HtsResult<()> {
            let value = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[x.into()],
                )?
                .l()?;
            let args = env.new_object_array(1, "java/lang/Object", &value)?;
            let formatted = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&pattern).into(), (&args).into()],
                )?
                .l()?;
            env.set_object_array_element(&out, i as i32, formatted)?;
            Ok(())
        })?;
    }
    joinValues(env, &out)
}

pub(crate) fn joinValues<'j>(
    env: &mut JNIEnv<'j>,
    values: &JObjectArray,
) -> HtsResult<JString<'j>> {
    let delimiter = env.new_string(",")?;
    Ok(JString::from(
        env.call_static_method(
            "org/apache/commons/lang3/StringUtils",
            "join",
            "([Ljava/lang/Object;Ljava/lang/String;)Ljava/lang/String;",
            &[values.into(), (&delimiter).into()],
        )?
        .l()?,
    ))
}

/// Concrete members of AlleleSpecificAnnotation in the pinned registry,
/// including subclasses of AS_RankSumTest and AS_StrandBiasTest.
pub fn isAlleleSpecific(annotation: &str) -> bool {
    matches!(
        annotation,
        "AS_BaseQualityRankSumTest"
            | "AS_FisherStrand"
            | "AS_InbreedingCoeff"
            | "AS_MappingQualityRankSumTest"
            | "AS_QualByDepth"
            | "AS_RMSMappingQuality"
            | "AS_ReadPosRankSumTest"
            | "AS_StrandBiasMutectAnnotation"
            | "AS_StrandOddsRatio"
            | "AssemblyComplexity"
            | "UniqueAltReadCount"
    )
}
