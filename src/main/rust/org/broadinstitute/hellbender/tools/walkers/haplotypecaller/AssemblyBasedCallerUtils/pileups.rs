//! LocusIteratorByState's single-sample, NO_DOWNSAMPLING projection for HC.
#![allow(non_snake_case)]
use crate::{
    alignment_cursor::{malformed, Cursor},
    failure::{Failure, HtsResult},
    pileup_element::PileupElement,
    read_coordinate_comparator_native::ReadCoordinateComparator,
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    reference_confidence_model::native::ReferenceRead,
    simple_interval::SimpleInterval,
};

use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};

/// One named, mapped, realigned read on the active region's contig. The
/// evidence list has already been partitioned to a single sample. Each read
/// owns its transient indel cache even if it shares a name with another read.
pub struct ReferenceEvidence<'r, Bounds = ()> {
    record: &'r SAMRecord,
    adaptorBoundary: i32,
    pub read: ReferenceRead<'r, Bounds>,
}

impl<'r, Bounds> ReferenceEvidence<'r, Bounds> {
    pub fn new(record: &'r SAMRecord, read: ReferenceRead<'r, Bounds>) -> HtsResult<Self> {
        Ok(Self {
            record,
            adaptorBoundary: getAdaptorBoundary(record)?,
            read,
        })
    }
    pub fn getAdaptorBoundary(&self) -> i32 {
        self.adaptorBoundary
    }
    fn step(&self, contig: &str, cursor: &mut Cursor) -> HtsResult<Option<u8>> {
        let (cigar, len) = self.read.alignment();
        cursor.stepForwardOnGenome(cigar, len, |edge| {
            let end = match self.record.getAlignmentEnd() {
                Ok(end) => end,
                Err(e) => return Failure(3, e.to_string()),
            };
            malformed(
                self.record.getReadName().unwrap_or("null"),
                contig,
                self.record.getAlignmentStart(),
                end,
                cigar,
                edge,
            )
        })
    }
}

/// Preserve read order within each pileup and materialize empty loci too.
/// Just as in the original, advancing LIBS after the final matching locus
/// may read ahead to one nonempty column past the requested span.
pub fn getPileupsOverReference<'a, 'r: 'a, Bounds>(
    header: &SAMFileHeader,
    activeRegionSpan: &SimpleInterval,
    evidence: &'a [ReferenceEvidence<'r, Bounds>],
) -> HtsResult<Vec<Vec<PileupElement<'a, ReferenceRead<'r, Bounds>>>>> {
    let start = activeRegionSpan.getStart();
    let end = activeRegionSpan.getEnd();
    let contig = activeRegionSpan.getContig();
    let mut order: Vec<_> = evidence.iter().collect();
    if order.iter().any(|r| {
        r.record.getReferenceName() != contig
            || !crate::read_walker_native::mapped(r.record)
            || r.record.getReadName().is_none()
    }) {
        return Err(Failure(
            69,
            "HC reference pileups require named, mapped reads from the region contig".into(),
        ));
    }
    let comparator = ReadCoordinateComparator { header };
    order.sort_by(|a, b| comparator.compare(a.record, b.record));
    let mut pending = order.into_iter().peekable();
    let mut result: Vec<Vec<_>> = (start..=end).map(|_| Vec::new()).collect();
    let mut active: Vec<(&ReferenceEvidence<'r, Bounds>, Cursor, u8)> = Vec::new();
    let mut position = 0;
    loop {
        if active.is_empty() {
            let Some(read) = pending.peek() else { break };
            position = read.record.getAlignmentStart();
        }
        while let Some(read) = pending.next_if(|r| r.record.getAlignmentStart() == position) {
            let mut cursor = Cursor::new();
            if let Some(op) = read.step(contig, &mut cursor)? {
                active.push((read, cursor, op));
            }
        }

        let mut visible = false;
        let in_span = position >= start && position <= end;
        if in_span {
            result[(position - start) as usize].reserve(active.len());
        }
        for &(read, ref cursor, op) in &active {
            // This LIBS overload includes deletions but not skipped regions.
            if op == b'N' || isBaseInsideAdaptor(read.record, read.adaptorBoundary, position) {
                continue;
            }
            let (cigar, len) = read.read.alignment();
            if cursor.readOffset == -1 || cursor.readOffset == len {
                return Err(Failure(3,"java.lang.IllegalStateException: Cannot make a pileup element from an edge alignment state".into()));
            }
            visible = true;
            if in_span {
                result[(position - start) as usize].push(PileupElement::new(
                    &read.read,
                    cursor.readOffset,
                    &cigar[cursor.currentCigarElementOffset as usize],
                    cursor.currentCigarElementOffset,
                    cursor.offsetIntoCurrentCigarElement,
                ));
            }
        }
        // Finish updating the read states before returning the column. A
        // deletion at the right edge must still surface a malformed read.
        let mut kept = 0;
        for i in 0..active.len() {
            let (read, cursor, op) = &mut active[i];
            if let Some(next) = read.step(contig, cursor)? {
                *op = next;
                if kept != i {
                    active.swap(kept, i);
                }
                kept += 1;
            }
        }
        active.truncate(kept);
        if visible && position > end {
            break;
        }
        position = position.wrapping_add(1);
    }
    Ok(result)
}
