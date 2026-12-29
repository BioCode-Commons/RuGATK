//! Shared GATKRead display for SAMRecord-backed readers.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::sam_error, read_walker_native::mapped};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub fn commonToString(read: &SAMRecord) -> HtsResult<String> {
    // A missing CIGAR is exposed as empty. Never request the alignment
    // end of an unmapped record or of a record without a CIGAR.
    let unmapped = !mapped(read) || read.getCigar().map_err(sam_error)?.isEmpty();
    let name = read.getReadName().unwrap_or("null");
    if unmapped {
        return Ok(format!("{name} UNMAPPED"));
    }
    let end = read.getAlignmentEnd().map_err(sam_error)?;
    Ok(format!(
        "{name} {}:{}-{end}",
        read.getReferenceName(),
        read.getAlignmentStart()
    ))
}
