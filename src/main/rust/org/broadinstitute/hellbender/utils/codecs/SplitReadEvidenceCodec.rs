//! SplitReadEvidenceCodec.decode(String).
use crate::failure::HtsResult;
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 5)?;
    let start = parseUnsignedInt(t[1])?.wrapping_add(1);
    if !matches!(t[2], "left" | "right") {
        return Err(illegal(format!("Invalid direction: {}", t[2])));
    }
    parseUnsignedInt(t[3])?;
    Ok(Some(Feature::point(t[0], start)))
}
