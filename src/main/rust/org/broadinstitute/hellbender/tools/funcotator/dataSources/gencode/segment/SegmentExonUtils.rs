use super::{gencode::Tx, overlaps::SegmentExonOverlaps, AnnotatedInterval};
fn findInclusiveExonIndex(tx: &Tx, p: i32, is_start: bool) -> Option<usize> {
    let exons = &tx.exons;
    if let Some(e) = exons.iter().find(|e| e.start <= p && p <= e.end) {
        return e.number.checked_sub(1);
    }
    let i = exons.partition_point(|e| e.end < p);
    if i == 0 || i == exons.len() {
        return None;
    }
    let offset = if tx.reverse { exons.len() - i } else { i };
    Some(offset - usize::from(tx.reverse == is_start))
}
fn determineSegmentOverlapDirection(reverse: bool, is_start: bool) -> char {
    if reverse == is_start {
        '-'
    } else {
        '+'
    }
}
pub(super) fn determineSegmentExonPosition(
    tx: &Tx,
    segment: &AnnotatedInterval,
) -> SegmentExonOverlaps {
    let point = |p, start| {
        findInclusiveExonIndex(tx, p, start)
            .map(|i| format!("{i}{}", determineSegmentOverlapDirection(tx.reverse, start)))
            .unwrap_or_default()
    };
    SegmentExonOverlaps {
        segmentStartExonOverlap: point(segment.getStart(), true),
        segmentEndExonOverlap: point(segment.getEnd(), false),
    }
}
