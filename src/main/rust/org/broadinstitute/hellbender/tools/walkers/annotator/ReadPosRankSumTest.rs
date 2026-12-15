//! Read distance used by ReadPosRankSumTest and ReadPosition.
#![allow(non_snake_case)]
use crate::{
    per_allele_annotation::{Read, Variant},
    read_utils::{getReadIndexForReferenceCoordinateInCigar, getSoftStart},
};

pub fn getReadPosition(read: &Read, vc: &Variant) -> Option<f64> {
    let cigar = read.cigar;
    if read.start == vc.end.wrapping_add(1)
        && cigar.iter().find(|e| !matches!(e.operator, b'H' | b'S')).is_some_and(|e| e.operator == b'I')
    {
        return Some(0.0);
    }
    let (index, _) = getReadIndexForReferenceCoordinateInCigar(
        getSoftStart(read.start, cigar), cigar, vc.start,
    )?;
    let leading = cigar.first()?;
    let trailing = cigar.last()?;
    let left = index.wrapping_add(if leading.operator == b'H' { leading.length } else { 0 });
    let right = read.length.wrapping_sub(1).wrapping_sub(index)
        .wrapping_add(if trailing.operator == b'H' { trailing.length } else { 0 });
    Some(f64::from(left.min(right)))
}

pub fn isUsableRead(read: &Read, vc: &Variant) -> bool {
    crate::per_allele_annotation::isUsableRead(read)
        && getSoftStart(read.start, read.cigar) <= vc.end.wrapping_add(1)
        && crate::read_utils::getSoftEnd(read.end, read.cigar) >= vc.start
}
