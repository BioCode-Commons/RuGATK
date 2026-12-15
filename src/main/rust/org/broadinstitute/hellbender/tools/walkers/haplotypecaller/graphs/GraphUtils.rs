//! Common sequences at the ends of graph vertices.
#![allow(non_snake_case)]
use crate::{kmer::bounds, reference_types::HtsResult, seq_vertex::SeqVertex};
pub fn getKmers(vertices: &[SeqVertex]) -> Vec<&[u8]> {
    vertices.iter().map(|v| v.getSequence()).collect()
}
pub fn minKmerLength(kmers: &[&[u8]]) -> i32 {
    kmers.iter().map(|s| s.len() as i32).min().unwrap_or(0)
}
pub fn commonMaximumPrefixLength(k: &[&[u8]]) -> i32 {
    let n = minKmerLength(k);
    for i in 0..n as usize {
        if k[1..].iter().any(|s| s[i] != k[0][i]) {
            return i as i32;
        }
    }
    n
}
pub fn commonMaximumSuffixLength(k: &[&[u8]], minLength: i32) -> HtsResult<i32> {
    for i in 0..minLength {
        let mut iter = k.iter();
        let first = iter.next().ok_or_else(|| {
            crate::reference_types::Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            )
        })?;
        let at = |s: &[u8]| {
            s.len()
                .checked_sub(i as usize + 1)
                .map(|n| s[n])
                .ok_or_else(|| bounds(s.len() as i32 - i - 1, s.len()))
        };
        let b = at(first)?;
        for s in iter {
            if at(s)? != b {
                return Ok(i);
            }
        }
    }
    Ok(minLength)
}
