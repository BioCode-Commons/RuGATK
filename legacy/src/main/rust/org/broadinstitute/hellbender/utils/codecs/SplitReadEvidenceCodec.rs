//! SplitReadEvidenceCodec.decode(String).
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
use crate::reference_types::HtsResult;
use jni::JNIEnv;
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 5)?;
    let start = parseUnsignedInt(env, t[1])?.wrapping_add(1);
    if !matches!(t[2], "left" | "right") {
        return Err(illegal(format!("Invalid direction: {}", t[2])));
    }
    parseUnsignedInt(env, t[3])?;
    Ok(Some(Feature::point(t[0], start)))
}
