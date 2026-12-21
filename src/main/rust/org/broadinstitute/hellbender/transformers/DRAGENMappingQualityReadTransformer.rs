//! DRAGEN extended XQ mapping qualities and their piecewise phred transform.
#![allow(non_snake_case)]
use crate::{
    allele_list::invalid,
    gatk_exception::GATKException,
    reference_types::{text, Failure, HtsResult},
    sam_record_read::Attributes,
};
use jni::{objects::JObject, JNIEnv};

pub const EXTENDED_MAPPING_QUALITY_READ_TAG: &str = "XQ";

fn message(env: &mut JNIEnv, prefix: &str, val: i32, suffix: &str) -> HtsResult<String> {
    let start = env.new_string(prefix)?;
    let b = env.new_object(
        "java/lang/StringBuilder",
        "(Ljava/lang/String;)V",
        &[(&start).into()],
    )?;
    env.call_method(&b, "append", "(I)Ljava/lang/StringBuilder;", &[val.into()])?;
    let end = env.new_string(suffix)?;
    env.call_method(
        &b,
        "append",
        "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
        &[(&end).into()],
    )?;
    text(env, &b, "toString")
}

pub fn mapMappingQualityToPhredLikelihoodScore(env: &mut JNIEnv, val: i32) -> HtsResult<f64> {
    const X: [i32; 6] = [0, 30, 60, 100, 200, 256];
    const Y: [i32; 6] = [0, 30, 40, 45, 50, 50];
    for i in 1..X.len() {
        if val <= X[i] {
            let xfactor = 1.0 * val.wrapping_sub(X[i - 1]) as f64 / (X[i] - X[i - 1]) as f64;
            return Ok(Y[i - 1] as f64 + xfactor * (Y[i] - Y[i - 1]) as f64);
        }
    }
    Err(GATKException::new(message(
        env,
        "Something went wrong trying to map an an invalid XQ tag '",
        val,
        "' val must fall between 0 and 250",
    )?)
    .into_failure())
}

pub fn apply<'r, 'j>(env: &mut JNIEnv, read: &'r JObject<'j>) -> HtsResult<&'r JObject<'j>> {
    let mut attributes = Attributes::new(env, read);
    if attributes.hasAttribute(Some(EXTENDED_MAPPING_QUALITY_READ_TAG))? {
        let mq = attributes
            .getAttributeAsInteger(EXTENDED_MAPPING_QUALITY_READ_TAG)?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        if !(0..=255).contains(&mq) {
            return Err(invalid(message(
                env,
                "mapping quality must be >= 0 and <= 255 \nMappingQuality: ",
                mq,
                "",
            )?));
        }
        env.call_method(read, "setMappingQuality", "(I)V", &[mq.into()])?;
    }
    Ok(read)
}
