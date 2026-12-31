//! Shared overlap adjustment for HaplotypeCaller and Mutect2.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
    read_utils_native::{getReadIndexForReferenceCoordinate, getSoftStart},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

const HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL: i8 = 20;

fn bounds(index: i32, length: usize) -> Failure {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

/// The reads are paired by name by FragmentCollection. Keep Java's strict
/// comparison for ties and its index-based overlap even across indels.
pub(crate) fn adjustQualsOfOverlappingPairedFragments(
    left: &mut SAMRecord,
    right: &mut SAMRecord,
    setConflictingToZero: bool,
    halfOfPcrSnvQual: Option<i32>,
    halfOfPcrIndelQual: Option<i32>,
) -> HtsResult<()> {
    let l = getSoftStart(left)?;
    let r = getSoftStart(right)?;
    let (first, second, firstSoft, secondSoft) = if l < r {
        (left, right, l, r)
    } else {
        (right, left, r, l)
    };
    if first.getReadName().is_none() {
        return Err(exception("java.lang.NullPointerException",
                    "Cannot invoke \"String.equals(Object)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getName()\" is null"));
    }
    let end = first.getAlignmentEnd().map_err(sam_error)?;
    let start = second.getAlignmentStart();
    if end < start || first.getReferenceName() != second.getReferenceName() {
        return Ok(());
    }
    let firstCigar = first.getCigar().map_err(sam_error)?;
    let Some((offset, op)) = getReadIndexForReferenceCoordinate(firstSoft, firstCigar, start)
    else {
        return Ok(());
    };
    if offset == -1 || op.isClipping() {
        return Ok(());
    }
    let firstEnd =
        getReadIndexForReferenceCoordinate(firstSoft, firstCigar, end).map_or(-1, |p| p.0);
    let secondCigar = second.getCigar().map_err(sam_error)?;
    let secondEnd = getReadIndexForReferenceCoordinate(
        secondSoft,
        secondCigar,
        second.getAlignmentEnd().map_err(sam_error)?,
    )
    .map_or(-1, |p| p.0);
    let secondOffset =
        getReadIndexForReferenceCoordinate(secondSoft, secondCigar, start).map_or(-1, |p| p.0);
    let length = firstEnd
        .wrapping_sub(offset)
        .min(secondEnd.wrapping_sub(secondOffset))
        .wrapping_add(1);
    let snvLimit = halfOfPcrSnvQual.unwrap_or(i32::from(HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL));
    let a = first.getReadBases().unwrap_or_default();
    let b = second.getReadBases().unwrap_or_default();
    // GATKRead.getBaseQualities returns an independent array. Do not
    // partially update reads if an index check on a later base fails.
    let mut aq = first.getBaseQualities().unwrap_or_default().to_vec();
    let mut bq = second.getBaseQualities().unwrap_or_default().to_vec();
    for i in 0..length {
        let x = offset.wrapping_add(i);
        let y = secondOffset.wrapping_add(i);
        let aBase = a.get(x as usize).ok_or_else(|| bounds(x, a.len()))?;
        let bBase = b.get(y as usize).ok_or_else(|| bounds(y, b.len()))?;
        let agree = aBase == bBase;
        if agree || setConflictingToZero {
            let adjust = |q: &mut [u8], idx: i32| -> HtsResult<()> {
                let n = q.len();
                let slot = q.get_mut(idx as usize).ok_or_else(|| bounds(idx, n))?;
                *slot = if agree {
                    i32::from(*slot as i8).min(snvLimit) as u8
                } else {
                    0
                };
                Ok(())
            };
            adjust(&mut aq, x)?;
            adjust(&mut bq, y)?;
        }
    }
    first.setBaseQualities(aq);
    second.setBaseQualities(bq);
    if let Some(limit) = halfOfPcrIndelQual {
        use crate::read_utils_native::{getBaseDeletionQualities, getBaseInsertionQualities};
        let mut ai = getBaseInsertionQualities(first, None)?;
        let mut ad = getBaseDeletionQualities(first, None)?;
        let mut bi = getBaseInsertionQualities(second, None)?;
        let mut bd = getBaseDeletionQualities(second, None)?;
        for i in 0..length {
            let x = offset.wrapping_add(i);
            let y = secondOffset.wrapping_add(i);
            for (array, index) in [(&mut ad, x), (&mut ai, x), (&mut bd, y), (&mut bi, y)] {
                let n = array.len();
                let slot = array.get_mut(index as usize).ok_or_else(|| bounds(index, n))?;
                *slot = i32::from(*slot as i8).min(limit) as u8;
            }
        }
        for (read, del, ins) in [(first, ad, ai), (second, bd, bi)] {
            crate::read_utils_native::setDeletionBaseQualities(read, &del)?;
            crate::read_utils_native::setInsertionBaseQualities(read, &ins)?;
        }
    }
    Ok(())
}
