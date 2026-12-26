//! SiteDepthCodec.decode(String), including SiteDepth constructor validation.
use crate::failure::HtsResult;
use crate::feature_codec::{columns, illegal, parseUnsignedInt, Feature};
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let t = columns(line, 7)?;
    let pos = parseUnsignedInt(t[1])?.wrapping_add(1);
    let mut invalid = false;
    for n in &t[3..] {
        invalid |= parseUnsignedInt(n)? < 0
    }
    if pos <= 0 {
        return Err(illegal("starting position must be positive"));
    }
    if invalid {
        return Err(illegal("depth must be non-negative"));
    }
    Ok(Some(Feature::point(t[0], pos)))
}

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use super::*;
    use crate::site_depth::SiteDepth;
    use std::fmt::Write;

    pub(crate) fn decode(line: &str) -> HtsResult<Option<SiteDepth>> {
        let t=columns(line,7)?;
        let position=parseUnsignedInt(t[1])?.wrapping_add(1);
        let mut depths=[0;4];
        for (slot,value) in depths.iter_mut().zip(&t[3..]) { *slot=parseUnsignedInt(value)?; }
        if position<=0 { return Err(illegal("starting position must be positive")); }
        if depths.iter().any(|&d| d<0) { return Err(illegal("depth must be non-negative")); }
        Ok(Some(SiteDepth {sample:t[2].to_owned(),contig:t[0].to_owned(),position,depths}))
    }

    pub(crate) fn encode(f: &SiteDepth, out: &mut String) {
        let [a,c,g,t]=f.depths;
        let _=write!(out,"{}\t{}\t{}\t{a}\t{c}\t{g}\t{t}",f.contig,f.position.wrapping_sub(1),f.sample);
    }
}
