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
