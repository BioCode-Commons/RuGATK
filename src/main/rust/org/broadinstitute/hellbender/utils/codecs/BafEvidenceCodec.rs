//! BafEvidenceCodec.decode(String). IndexFactory only consumes the location.
use crate::failure::{Failure, HtsResult};
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
use rupicard_jdk::java::lang::{double, j_str::JStr};
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 4)?;
    let pos = parseUnsignedInt(t[1])?.wrapping_add(1);
    double::parseDouble(&JStr::from(t[2])).map_err(|e| Failure(3, e.to_string()))?;
    if pos <= 0 {
        return Err(illegal("starting position must be positive"));
    }
    Ok(Some(Feature::point(t[0], pos)))
}
