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

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use super::*;
    use crate::split_read_evidence::SplitReadEvidence;
    use std::fmt::Write;

    pub(crate) fn decode(line: &str) -> HtsResult<Option<SplitReadEvidence>> {
        let t=columns(line,5)?;
        let position=parseUnsignedInt(t[1])?.wrapping_add(1);
        let strand=match t[2] {
            "right"=>true, "left"=>false,
            other=>return Err(illegal(format!("Invalid direction: {other}"))),
        };
        Ok(Some(SplitReadEvidence {
            sample:t[4].to_owned(),contig:t[0].to_owned(),position,
            count:parseUnsignedInt(t[3])?,strand,
        }))
    }

    pub(crate) fn encode(f: &SplitReadEvidence, out: &mut String) {
        let direction=if f.strand {"right"}else{"left"};
        let _=write!(out,"{}\t{}\t{direction}\t{}\t{}",f.contig,f.position.wrapping_sub(1),f.count,f.sample);
    }
}
