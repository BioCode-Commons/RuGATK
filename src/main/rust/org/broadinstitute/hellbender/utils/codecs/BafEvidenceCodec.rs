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

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use super::*;
    use crate::baf_evidence::BafEvidence;
    use std::fmt::Write;

    pub(crate) fn decode(line: &str) -> HtsResult<Option<BafEvidence>> {
        let t=columns(line,4)?;
        let position=parseUnsignedInt(t[1])?.wrapping_add(1);
        let value=double::parseDouble(&JStr::from(t[2])).map_err(|e| Failure(3,e.to_string()))?;
        if position<=0 { return Err(illegal("starting position must be positive")); }
        Ok(Some(BafEvidence {sample:t[3].to_owned(),contig:t[0].to_owned(),position,value}))
    }

    pub(crate) fn encode(f: &BafEvidence, out: &mut String) {
        let _=write!(out,"{}\t{}\t",f.contig,f.position.wrapping_sub(1));
        // DecimalFormat("#.00"), US symbols, two fractional digits and
        // half-even rounding of the binary64 value. No leading zero.
        if f.value.is_nan() { out.push_str("NaN"); }
        else {
            if f.value.is_sign_negative() { out.push('-'); }
            if f.value.is_infinite() { out.push('∞'); }
            else {
                let fixed=format!("{:.2}",f.value.abs());
                out.push_str(fixed.strip_prefix("0.").map_or(&fixed, |_| &fixed[1..]));
            }
        }
        let _=write!(out,"\t{}",f.sample);
    }
}
