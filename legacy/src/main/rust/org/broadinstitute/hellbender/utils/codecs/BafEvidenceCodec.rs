//! BafEvidenceCodec.decode(String). IndexFactory only consumes the location.
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
use crate::reference_types::HtsResult;
use jni::JNIEnv;
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 4)?;
    let pos = parseUnsignedInt(env, t[1])?.wrapping_add(1);
    let value = env.new_string(t[2])?;
    env.call_static_method(
        "java/lang/Double",
        "parseDouble",
        "(Ljava/lang/String;)D",
        &[(&value).into()],
    )?;
    if pos <= 0 {
        return Err(illegal("starting position must be positive"));
    }
    Ok(Some(Feature::point(t[0], pos)))
}
