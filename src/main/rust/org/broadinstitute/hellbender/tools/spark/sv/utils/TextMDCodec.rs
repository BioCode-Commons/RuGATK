//! Parse the contiguous prefix matched by the Java MD pattern.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
pub(crate) enum MDElement {
    Match(i32),
    Mismatch,
    Deletion(i32),
}
impl MDElement {
    pub(crate) fn getLength(&self) -> i32 {
        match *self {
            Self::Match(len) | Self::Deletion(len) => len,
            Self::Mismatch => 1,
        }
    }
}
pub(crate) fn parseMDString(mdString: &str) -> HtsResult<Vec<MDElement>> {
    let mut results = Vec::new();
    let md = mdString.as_bytes();
    let mut i = 0;
    let base = |b: u8| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'T' | b'G' | b'N');
    while i < md.len() {
        if md[i].is_ascii_digit() {
            let start = i;
            while i < md.len() && md[i].is_ascii_digit() {
                i += 1;
            }
            let raw = &mdString[start..i];
            let len = parseInt(&JStr::from(raw)).map_err(|_| {
                Failure(
                    3,
                    format!("java.lang.NumberFormatException: For input string: \"{raw}\""),
                )
            })?;
            results.push(MDElement::Match(len));
        } else if base(md[i]) {
            results.push(MDElement::Mismatch);
            i += 1;
        } else if md[i] == b'^' && i + 1 < md.len() && base(md[i + 1]) {
            i += 1;
            let start = i;
            while i < md.len() && base(md[i]) {
                i += 1;
            }
            results.push(MDElement::Deletion((i - start) as i32));
        } else {
            break;
        }
    }
    Ok(results)
}
