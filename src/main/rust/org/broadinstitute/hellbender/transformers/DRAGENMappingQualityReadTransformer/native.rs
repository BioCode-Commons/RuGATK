//! Apply DRAGEN's optional XQ tag without modifying the source SAM record.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub(crate) fn apply(read: &SAMRecord) -> HtsResult<i32> {
    let quality = read
        .getIntegerAttribute("XQ")
        .map_err(|e| sam_error(e.into()))?
        .unwrap_or_else(|| read.getMappingQuality());
    if !(0..=255).contains(&quality) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("mapping quality must be >= 0 and <= 255 \nMappingQuality: {quality}"),
        ));
    }
    Ok(quality)
}
