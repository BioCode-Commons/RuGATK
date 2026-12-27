//! BaseQualityRankSumTest's read value and key. The inherited statistical test
//! and its formatting remain at their original call sites.
#![allow(non_snake_case)]

#[cfg(feature = "htsjdk-jni")]
use jni::{errors::Result, objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn fromRead(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
) -> crate::failure::HtsResult<Option<f64>> {
    crate::read_utils_native::getReadBaseQualityAtReferenceCoordinate(read, vc.getStart())
        .map(getReadBaseQuality)
}
