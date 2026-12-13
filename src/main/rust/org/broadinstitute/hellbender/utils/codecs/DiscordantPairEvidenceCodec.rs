//! DiscordantPairEvidenceCodec.decode(String). DiscordantPairEvidence.getEnd returns getStart().
use crate::feature_codec::{columns, parseUnsignedInt, Feature};
use crate::reference_types::HtsResult;
use jni::JNIEnv;
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 7)?;
    let start = parseUnsignedInt(env, t[1])?.wrapping_add(1);
    parseUnsignedInt(env, t[4])?;
    Ok(Some(Feature::point(t[0], start)))
}
