//! Location-bearing subset passed to HTSJDK IndexCreator.addFeature. Some GATK SV
//! feature types allow coordinates that the GATK SimpleInterval constructor rejects.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};
pub(crate) struct Feature {
    contig: String,
    start: i32,
    end: i32,
}
impl Feature {
    pub(crate) fn new(contig: &str, start: i32, end: i32) -> Self {
        Self {
            contig: contig.to_owned(),
            start,
            end,
        }
    }
    pub(crate) fn point(contig: &str, pos: i32) -> Self {
        Self::new(contig, pos, pos)
    }
    pub(crate) fn getContig(&self) -> &str {
        &self.contig
    }
    pub(crate) fn getStart(&self) -> i32 {
        self.start
    }
    pub(crate) fn getEnd(&self) -> i32 {
        self.end
    }
}
impl From<SimpleInterval> for Feature {
    fn from(s: SimpleInterval) -> Self {
        Self::new(s.getContig(), s.getStart(), s.getEnd())
    }
}
pub(crate) fn illegal(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
pub(crate) fn columns(line: &str, n: usize) -> HtsResult<Vec<&str>> {
    let t: Vec<_> = line.split('\t').collect();
    if t.len() != n {
        return Err(illegal(format!("Invalid number of columns: {}", t.len())));
    }
    Ok(t)
}

#[cfg(feature = "jvm-free")]
impl ruhtsjdk::htsjdk::samtools::util::Locatable for Feature {
    fn getContig(&self) -> Option<&str> {
        Some(&self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
}
#[cfg(feature = "jvm-free")]
impl ruhtsjdk::htsjdk::tribble::Feature for Feature {}

pub(crate) fn parseInt(value: &str) -> HtsResult<i32> {
    value
        .parse()
        .or_else(|_| integer::parseInt(&JStr::from(value)).map_err(|e| Failure(3, e.to_string())))
}

pub(crate) fn parseUnsignedInt(value: &str) -> HtsResult<i32> {
    if let Ok(n) = value.parse::<u32>() {
        return Ok(n as i32);
    }
    parseUnsignedSlow(value)
}

// Integer.parseUnsignedInt accepts BMP decimal digits and checks the value
// against unsigned int only after parsing the entire signed long.
#[cold]
fn parseUnsignedSlow(value: &str) -> HtsResult<i32> {
    let error = |message: String| Failure(3, format!("java.lang.NumberFormatException: {message}"));
    let invalid = || error(format!("For input string: \"{value}\""));
    if value.starts_with('-') {
        return Err(error(format!(
            "Illegal leading minus sign on unsigned string {value}."
        )));
    }
    let digits = value.strip_prefix('+').unwrap_or(value);
    if digits.is_empty() {
        return Err(invalid());
    }
    let mut n = 0i64;
    for ch in digits.chars() {
        let digit = if ch.is_ascii_digit() {
            i64::from(ch as u8 - b'0')
        } else {
            i64::from(
                integer::parseInt(&JStr::from(ch.to_string().as_str())).map_err(|_| invalid())?,
            )
        };
        n = n
            .checked_mul(10)
            .and_then(|v| v.checked_add(digit))
            .ok_or_else(invalid)?;
    }
    u32::try_from(n).map(|v| v as i32).map_err(|_| {
        error(format!(
            "String value {value} exceeds range of unsigned int."
        ))
    })
}
