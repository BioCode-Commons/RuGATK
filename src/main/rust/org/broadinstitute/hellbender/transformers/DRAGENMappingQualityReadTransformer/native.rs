//! DRAGEN's optional XQ tag for read-only and post-filter callers.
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
    checkMappingQuality(quality)
}

/// HaplotypeCaller applies this only after all read filters have passed.
/// If XQ is absent Java leaves the read completely untouched.
pub(crate) fn applyToRead(read: &mut SAMRecord) -> HtsResult<()> {
    if let Some(quality) = crate::read_walker_native::getAttributeAsInteger(read, "XQ")? {
        read.setMappingQuality(checkMappingQuality(quality)?);
    }
    Ok(())
}

fn checkMappingQuality(quality: i32) -> HtsResult<i32> {
    if !(0..=255).contains(&quality) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("mapping quality must be >= 0 and <= 255 \nMappingQuality: {quality}"),
        ));
    }
    Ok(quality)
}

pub fn mapMappingQualityToPhredLikelihoodScore(val: i32) -> HtsResult<f64> {
    const X: [i32; 6] = [0, 30, 60, 100, 200, 256];
    const Y: [i32; 6] = [0, 30, 40, 45, 50, 50];
    for i in 1..X.len() {
        if val <= X[i] {
            let xfactor = 1.0 * val.wrapping_sub(X[i - 1]) as f64 / (X[i] - X[i - 1]) as f64;
            return Ok(Y[i - 1] as f64 + xfactor * (Y[i] - Y[i - 1]) as f64);
        }
    }
    Err(crate::failure::Failure(3,format!(
        "org.broadinstitute.hellbender.exceptions.GATKException: Something went wrong trying to map an an invalid XQ tag '{val}' val must fall between 0 and 250"
    )))
}
