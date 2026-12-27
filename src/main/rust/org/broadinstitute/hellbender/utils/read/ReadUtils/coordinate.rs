//! Reference coordinates on a projected assembly or read CIGAR.
use crate::cigar_utils::CigarElement;

/// A hit carries its read-consuming index. For an operator that does not
/// consume read bases the ABI selects first_read, using the original HTSJDK
/// call only after this half-open reference interval matched.
pub fn getReadIndexForReferenceCoordinate(
    first_read: i32,
    first_reference: i32,
    last_reference: i32,
    reference: i32,
) -> Option<i32> {
    (first_reference <= reference && reference < last_reference)
        .then(|| first_read.wrapping_add(reference.wrapping_sub(first_reference)))
}

/// Soft clips consume reference span in this coordinate system. For a deletion
/// or skipped region the offset is the first read index of that element.
pub fn getReadIndexForReferenceCoordinateInCigar(
    alignmentStart: i32,
    cigar: &[CigarElement],
    refCoord: i32,
) -> Option<(i32, &CigarElement)> {
    let mut first = alignmentStart;
    if refCoord < first {
        return None;
    }
    let mut offset = 0i32;
    for e in cigar {
        if e.consumes_reference_bases || e.operator == b'S' {
            let end = first.wrapping_add(e.length);
            if let Some(index) = getReadIndexForReferenceCoordinate(offset, first, end, refCoord) {
                return Some((if e.consumes_read_bases { index } else { offset }, e));
            }
            first = end;
        }
        if e.consumes_read_bases {
            offset = offset.wrapping_add(e.length);
        }
    }
    None
}
