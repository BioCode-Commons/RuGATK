//! HC's biallelic Event overload of TandemRepeat.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, haplotype_event_native::Event, queryname_sam::exception,
    tandem_utils::getNumTandemRepeatUnitsForBases,
};

/// The original reference context includes the leading match base. Exclude
/// this base both from the reference suffix and the two event alleles.
pub fn getNumTandemRepeatUnits(
    refBases: &[u8],
    windowStart: i32,
    event: &Event,
) -> HtsResult<Option<([i32; 2], Vec<u8>)>> {
    let startIndex = event.getStart().wrapping_add(1).wrapping_sub(windowStart);
    let remaining = refBases.get(startIndex as usize..).ok_or_else(|| {
        if startIndex < 0 {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: source index {startIndex} out of bounds for byte[{}]",
                    refBases.len()
                ),
            )
        } else {
            exception(
                "java.lang.IllegalArgumentException",
                format!("{startIndex} > {}", refBases.len()),
            )
        }
    })?;
    if event.refAllele().length() == event.altAllele().length() {
        return Ok(None);
    }
    fn withoutPad(bases: &[u8]) -> HtsResult<&[u8]> {
        bases
            .get(1..)
            .ok_or_else(|| exception("java.lang.IllegalArgumentException", "1 > 0"))
    }
    let reference = withoutPad(event.refAllele().getBases())?;
    let alternate = withoutPad(event.altAllele().getBases())?;
    let (lengths, unit) = getNumTandemRepeatUnitsForBases(reference, alternate, remaining);
    Ok((!lengths.contains(&0)).then_some((lengths, unit)))
}
