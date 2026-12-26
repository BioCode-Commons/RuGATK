//! DiscordantPairEvidenceCodec.decode(String). DiscordantPairEvidence.getEnd returns getStart().
use crate::failure::HtsResult;
use crate::feature_codec::{columns, parseUnsignedInt, Feature};
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 7)?;
    let start = parseUnsignedInt(t[1])?.wrapping_add(1);
    parseUnsignedInt(t[4])?;
    Ok(Some(Feature::point(t[0], start)))
}
