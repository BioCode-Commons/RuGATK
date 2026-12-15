//! Clipping used by the default HC graph-input path. Each LocusRead here
//! owns its arrays; the HTSJDK records shared across regions are never edited.
#![allow(non_snake_case)]
use crate::{
    clipping_op::{applyHardClipBases, applyRevertSoftClippedBases, applySoftClipBases},
    locus_iterator_by_state::LocusRead,
    read_utils::{getReadIndexForReferenceCoordinateInCigar, getSoftStart},
    reference_types::HtsResult,
};
pub(crate) fn revertSoftClippedBases(read: &mut LocusRead) -> HtsResult<()> {
    applyRevertSoftClippedBases(read)
}
fn clipEnds(
    read: &mut LocusRead,
    left: i32,
    right: i32,
    clip: fn(&mut LocusRead, i32, i32) -> HtsResult<()>,
) -> HtsResult<()> {
    let length = read.bases.len() as i32;
    if length == 0 {
        return Ok(());
    }
    if left >= right {
        return applyHardClipBases(read, 0, length - 1);
    }
    if right < length {
        clip(read, right, length - 1)?;
    }
    if left > 0 {
        clip(read, 0, left - 1)?;
    }
    Ok(())
}
pub(crate) fn hardClipSoftClippedBases(read: &mut LocusRead) -> HtsResult<()> {
    let (left, right) = softClipBounds(&read.cigar, read.bases.len() as i32);
    clipEnds(read, left, right, applyHardClipBases)
}

fn softClipBounds(cigar: &[crate::cigar_utils::CigarElement], length: i32) -> (i32, i32) {
    let mut left = 0;
    let mut right = length;
    let mut pos = 0;
    let mut aligned = false;
    for el in cigar {
        match el.operator {
            b'S' if aligned => right = pos,
            b'S' => left = pos + el.length,
            b'H' => (),
            _ => aligned = true,
        }
        if el.consumes_read_bases {
            pos += el.length;
        }
    }
    (left, right)
}
pub(crate) fn hardClipLowQualEnds(read: &mut LocusRead, lowQual: i8) -> HtsResult<()> {
    clipLowQualEnds(read, lowQual, applyHardClipBases)
}
pub(crate) fn softClipLowQualEnds(read: &mut LocusRead, lowQual: i8) -> HtsResult<()> {
    clipLowQualEnds(read, lowQual, applySoftClipBases)
}
fn clipLowQualEnds(
    read: &mut LocusRead,
    lowQual: i8,
    clip: fn(&mut LocusRead, i32, i32) -> HtsResult<()>,
) -> HtsResult<()> {
    let keep = |&q: &u8| (q as i8) > lowQual;
    let left = read.quals.iter().position(keep).unwrap_or(read.quals.len());
    let right = read.quals.iter().rposition(keep).map_or(0, |x| x + 1);
    clipEnds(read, left as i32, right as i32, clip)
}
fn clipByReferenceCoordinates(read: &mut LocusRead, reference: i32, left: bool) -> HtsResult<()> {
    let start = getSoftStart(read.start, &read.cigar);
    if let Some((index, el)) =
        getReadIndexForReferenceCoordinateInCigar(start, &read.cigar, reference)
    {
        let length = read.bases.len() as i32;
        if left {
            let stop = index - i32::from(!el.consumes_read_bases);
            if stop >= 0 {
                applyHardClipBases(read, 0, stop)?;
            }
        } else if index < length {
            applyHardClipBases(read, index, length - 1)?;
        }
    }
    Ok(())
}
pub(crate) fn hardClipAdaptorSequence(
    read: &mut LocusRead,
    mateStart: i32,
    validOrientation: bool,
) -> HtsResult<()> {
    if !validOrientation || read.fragmentLength == 0 {
        return Ok(());
    }
    let reverse = read.isReverseStrand();
    let boundary = if reverse {
        if read.end <= mateStart {
            return Ok(());
        }
        mateStart.wrapping_sub(1)
    } else {
        if read.start > mateStart.wrapping_add(read.fragmentLength) {
            return Ok(());
        }
        read.start.wrapping_add(read.fragmentLength.wrapping_abs())
    };
    if read.start <= boundary && boundary <= read.end {
        clipByReferenceCoordinates(read, boundary, reverse)?;
    }
    Ok(())
}
pub(crate) fn hardClipToRegion(read: &mut LocusRead, left: i32, right: i32) -> HtsResult<()> {
    if read.end < left || read.start > right {
        return clipEnds(read, 0, 0, applyHardClipBases);
    }
    if read.end > right {
        clipByReferenceCoordinates(read, right + 1, false)?;
    }
    if read.start < left {
        if read.end < left {
            return clipEnds(read, 0, 0, applyHardClipBases);
        }
        clipByReferenceCoordinates(read, left - 1, true)?;
    }
    Ok(())
}

/// PairHMM uses a private clipped copy, retaining the original evidence
/// record as the owner of the HMMQuals transient attribute.
pub(crate) fn hardClipPairHMMRead<'j>(
    adapter: &crate::pairhmm_input_score_imputator::PairHMMReadAdapter,
    env: &mut jni::JNIEnv<'j>,
    record: jni::objects::JObject<'j>,
) -> HtsResult<jni::objects::JObject<'j>> {
    use crate::clipping_op::applyPairHMMHardClip;
    let mut read = adapter.read(env, record)?.0;
    let length = read.getLength()? as i32;
    if length == 0 {
        return Ok(read.obj);
    }
    let mut cigar = read.getCigarElementsWith(|name, length| {
        let operator = if name == "EQ" {
            b'='
        } else {
            name.as_bytes()[0]
        };
        crate::cigar_utils::CigarElement {
            length,
            operator,
            consumes_read_bases: matches!(operator, b'M' | b'I' | b'S' | b'=' | b'X'),
            consumes_reference_bases: matches!(operator, b'M' | b'D' | b'N' | b'=' | b'X'),
        }
    })?;
    let (left, right) = softClipBounds(&cigar, length);
    // Right first, so the left coordinates still refer to the original bases.
    if right < length {
        let copy = applyPairHMMHardClip(adapter, &mut read, &mut cigar, right, length)?;
        read = adapter.read(env, copy)?.0;
    }
    if left > 0 && right > 0 {
        return applyPairHMMHardClip(adapter, &mut read, &mut cigar, 0, left.min(right));
    }
    Ok(read.obj)
}
