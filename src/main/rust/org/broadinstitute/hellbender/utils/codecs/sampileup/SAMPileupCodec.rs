//! SAMPileupCodec.decodeLoc indexes only the first two fields. Its full
//! decode(String) method is not used during indexing.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_codec::{parseInt, Feature},
};
pub(crate) fn decodeLoc(line: &str) -> HtsResult<Option<Feature>> {
    let bytes = line.as_bytes();
    let end = bytes
        .iter()
        .position(|b| matches!(b, b' ' | b'\t'))
        .unwrap_or(bytes.len());
    if end == bytes.len() {
        return Err(Failure(
            3,
            "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1"
                .to_owned(),
        ));
    }
    let after = if bytes[end] == b'\t' {
        end + 1
    } else {
        end + bytes[end..].iter().take_while(|&&b| b == b' ').count()
    };
    let value = line[after..].split([' ', '\t']).next().unwrap_or("");
    let pos=parseInt(value).map_err(|_|Failure(3,format!("htsjdk.tribble.exception.CodecLineParsingException: The SAM pileup line had unexpected position: {value}")))?;
    Ok(Some(Feature::point(&line[..end], pos)))
}

#[cfg(feature = "jvm-free")]
#[path = "SAMPileupCodec/native.rs"]
pub(crate) mod native;
