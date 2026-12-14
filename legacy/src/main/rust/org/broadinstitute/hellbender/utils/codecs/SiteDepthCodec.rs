//! SiteDepthCodec.decode(String), including SiteDepth constructor validation.
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
use crate::reference_types::HtsResult;
use jni::JNIEnv;
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 7)?;
    let pos = parseUnsignedInt(env, t[1])?.wrapping_add(1);
    let mut invalid = false;
    for n in &t[3..] {
        invalid |= parseUnsignedInt(env, n)? < 0
    }
    if pos <= 0 {
        return Err(illegal("starting position must be positive"));
    }
    if invalid {
        return Err(illegal("depth must be non-negative"));
    }
    Ok(Some(Feature::point(t[0], pos)))
}
