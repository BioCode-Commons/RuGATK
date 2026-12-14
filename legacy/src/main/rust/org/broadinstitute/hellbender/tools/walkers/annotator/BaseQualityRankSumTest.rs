//! BaseQualityRankSumTest's read value and key. The inherited statistical test
//! and its formatting remain at their original call sites.
#![allow(non_snake_case)]

use jni::{errors::Result, objects::JObject, JNIEnv};

pub fn getKeyNames<'j>(env: &mut JNIEnv<'j>, key: &JObject) -> Result<JObject<'j>> {
    // The original JVM constant supplies the interned key.
    env.call_static_method(
        "java/util/Collections",
        "singletonList",
        "(Ljava/lang/Object;)Ljava/util/List;",
        &[key.into()],
    )?
    .l()
}

pub fn getReadBaseQuality(quality: Option<i8>) -> Option<f64> {
    quality.map(f64::from)
}

// The original two-argument virtual entry delegates directly to the static
// getter. It shares this Rust implementation while preserving the Java frame.
pub use getReadBaseQuality as getElementForRead;
