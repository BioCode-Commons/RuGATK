//! Read-threading projection of a clipping operation on a mapped assembly read.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::{alignmentStartShift, clipCigar, revertSoftClips},
    locus_iterator_by_state::LocusRead,
    read_utils::getSoftStart,
    reference_types::{Failure, HtsResult},
};

pub(crate) fn applyHardClipBases(read: &mut LocusRead, start: i32, stop: i32) -> HtsResult<()> {
    let length = read.bases.len() as i32;
    if start < 0 || stop >= length || stop < start || start != 0 && stop != length - 1 {
        return Err(Failure(3, "Invalid tail clipping coordinates".into()));
    }
    let count = stop - start + 1;
    if count == length {
        read.bases.clear();
        read.quals.clear();
        read.cigar.clear();
        read.end = read.start - 1;
        return Ok(());
    }
    let cigar = clipCigar(&read.cigar, start, stop + 1, b'H')?;
    if start == 0 {
        read.start += alignmentStartShift(&read.cigar, count);
    }
    read.bases.drain(start as usize..=stop as usize);
    read.quals.drain(start as usize..=stop as usize);
    read.cigar = cigar;
    updateEnd(read);
    Ok(())
}

pub(crate) fn applyRevertSoftClippedBases(read: &mut LocusRead) -> HtsResult<()> {
    if !read
        .cigar
        .first()
        .into_iter()
        .chain(read.cigar.last())
        .any(|el| matches!(el.operator, b'H' | b'S'))
    {
        return Ok(());
    }
    let newStart = getSoftStart(read.start, &read.cigar);
    read.cigar = revertSoftClips(&read.cigar)?;
    read.start = newStart.max(1);
    if newStart <= 0 {
        applyHardClipBases(read, 0, -newStart)?;
        read.start = 1;
    }
    updateEnd(read);
    Ok(())
}

fn updateEnd(read: &mut LocusRead) {
    read.end = read.start - 1
        + read
            .cigar
            .iter()
            .filter(|el| el.consumes_reference_bases)
            .map(|el| el.length)
            .sum::<i32>();
}

/// The soft-clip operation preserves read and quality arrays for overlapping
/// fragment correction. Only the alignment is changed.
pub(crate) fn applySoftClipBases(read: &mut LocusRead, start: i32, stop: i32) -> HtsResult<()> {
    let length = read.bases.len() as i32;
    if length <= 2 {
        return Ok(());
    }
    let myStop = stop.min(start + length - 2);
    if start > 0 && myStop != length - 1 {
        return Err(Failure(
            3,
            format!(
                "java.lang.IllegalStateException: Cannot apply soft clipping operator to the middle of a read: {} to be clipped at {start}-{myStop}",
                read.getName()
            ),
        ));
    }
    let cigar = clipCigar(&read.cigar, start, myStop + 1, b'S')?;
    if start == 0 {
        read.start += alignmentStartShift(&read.cigar, stop + 1);
    }
    read.cigar = cigar;
    updateEnd(read);
    Ok(())
}
