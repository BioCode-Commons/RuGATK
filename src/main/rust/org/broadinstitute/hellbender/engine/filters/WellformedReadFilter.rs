//! The default ReadWalker filter, applied to an HTSJDK alignment record in Rust.
use crate::read_walker::source::{Header, ReadData};
use std::io;

pub(crate) fn test(read: &ReadData, header: &Header) -> io::Result<bool> {
    if read.mapped() {
        let Some((_, length, _)) = usize::try_from(read.ref_id)
            .ok()
            .and_then(|i| header.seqs.get(i))
        else {
            return Ok(false);
        };
        if read.start <= 0 || read.start > *length {
            return Ok(false);
        }
    }
    match read.tags.get(b"RG").and_then(|v| v.first()) {
        None => return Ok(false),
        Some(b'Z') => {}
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "non-string RG tag",
            ))
        }
    }
    if read.bases.is_empty() || read.bases.len() != read.qualities.len() {
        return Ok(false);
    }
    let mut read_length = 0i32;
    let mut span = 0i32;
    for &(n, op) in &read.cigar {
        if op == b'N' {
            return Ok(false);
        }
        if b"MIS=X".contains(&op) {
            read_length = read_length.wrapping_add(n);
        }
        if b"MD=X".contains(&op) {
            span = span.wrapping_add(n);
        }
    }
    Ok(!read.mapped() || (span >= 0 && read_length as usize == read.bases.len()))
}
