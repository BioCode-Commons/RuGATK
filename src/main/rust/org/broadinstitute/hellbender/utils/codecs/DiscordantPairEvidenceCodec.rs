//! DiscordantPairEvidenceCodec.decode(String). DiscordantPairEvidence.getEnd returns getStart().
use crate::failure::HtsResult;
use crate::feature_codec::{columns, parseUnsignedInt, Feature};
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 7)?;
    let start = parseUnsignedInt(t[1])?.wrapping_add(1);
    parseUnsignedInt(t[4])?;
    Ok(Some(Feature::point(t[0], start)))
}

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use super::*;
    use crate::discordant_pair_evidence::DiscordantPairEvidence;
    use std::fmt::Write;

    pub(crate) fn decode(line: &str) -> HtsResult<Option<DiscordantPairEvidence>> {
        let t=columns(line,7)?;
        Ok(Some(DiscordantPairEvidence {
            sample:t[6].to_owned(),contig:t[0].to_owned(),position:parseUnsignedInt(t[1])?.wrapping_add(1),
            startStrand:t[2]=="+",endContig:t[3].to_owned(),
            endPosition:parseUnsignedInt(t[4])?.wrapping_add(1),endStrand:t[5]=="+",
        }))
    }

    pub(crate) fn encode(f: &DiscordantPairEvidence, out: &mut String) {
        let strand = |flag| if flag {'+'}else{'-'};
        let _=write!(out,"{}\t{}\t{}\t{}\t{}\t{}\t{}",f.contig,f.position.wrapping_sub(1),
            strand(f.startStrand),f.endContig,f.endPosition.wrapping_sub(1),strand(f.endStrand),f.sample);
    }
}
