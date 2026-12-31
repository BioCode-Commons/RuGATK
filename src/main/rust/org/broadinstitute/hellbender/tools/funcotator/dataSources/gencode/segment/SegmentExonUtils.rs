use super::{gencode::Tx, overlaps::SegmentExonOverlaps, AnnotatedInterval, HtsResult};
use crate::{queryname_sam::exception, simple_interval::SimpleInterval};

// GencodeGtfFeature.NO_EXON_NUMBER is -1. The shared Rust row stores unsigned
// identifiers, so preserve the sentinel until the segment renderer reads it.
pub(super) const NO_EXON_NUMBER: usize = usize::MAX;

fn findInclusiveExonIndex(tx: &Tx, p: i32, is_start: bool) -> Option<i32> {
    let exons = &tx.exons;
    if let Some(e) = exons.iter().find(|e| e.start <= p && p <= e.end) {
        return (e.number != 0).then(|| e.number as i32 - 1);
    }
    let i = exons.partition_point(|e| e.end < p);
    if i == 0 || i == exons.len() {
        return None;
    }
    let offset = if tx.reverse { exons.len() - i } else { i };
    Some((offset - usize::from(tx.reverse == is_start)) as i32)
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
) -> HtsResult<SegmentExonOverlaps> {
    // A missing ordinal is legal until the selected transcript's endpoints
    // are used. Validate the same extent as Java after its stable ordinal
    // sort. Reverse-strand records are stored here in genomic order.
    if tx.exons.iter().any(|e| e.number == NO_EXON_NUMBER) {
        let mut order: Vec<_> = tx.exons.iter().collect();
        if tx.reverse {
            order.reverse();
        }
        order.sort_by_key(|e| e.number as i32);
        if tx.reverse {
            order.reverse();
        }
        SimpleInterval::validatePositions(
            Some(segment.getContig()),
            order[0].start,
            order[order.len() - 1].end,
        )
        .map_err(|e| exception(e.class, e.message))?;
    }
    let point = |p, start| {
        findInclusiveExonIndex(tx, p, start)
            .map(|i| format!("{i}{}", determineSegmentOverlapDirection(tx.reverse, start)))
            .unwrap_or_default()
    };
    Ok(SegmentExonOverlaps {
        segmentStartExonOverlap: point(segment.getStart(), true),
        segmentEndExonOverlap: point(segment.getEnd(), false),
    })
}
