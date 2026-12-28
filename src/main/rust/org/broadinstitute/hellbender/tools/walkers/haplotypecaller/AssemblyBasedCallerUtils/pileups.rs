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
    // Only interleave scoring with a cursor walk that cannot report a later
    // alignment error. This is a fast-path predicate, not a read filter.
    fn canStream(&self) -> bool {
        let (cigar, len) = self.read.alignment();
        let mut position = self.record.getAlignmentStart();
        if position <= 0 || len <= 0 || cigar.len() >= i32::MAX as usize
            || cigar.last().is_some_and(|e| e.operator == b'D')
        {
            return false;
        }
        let mut consumed = 0_i32;
        for e in cigar {
            if e.length <= 0 || e.length == i32::MAX {
                return false;
            }
            match e.operator {
                b'M' | b'=' | b'X' | b'I' | b'S' => {
                    if e.length > len - consumed {
                        return false;
                    }
                    consumed += e.length;
                    if matches!(e.operator, b'I' | b'S') {
                        continue;
                    }
                }
                b'H' | b'P' => continue,
                b'N' => (),
                b'D' if consumed > 0 => (),
                _ => return false,
            }
            let Some(next) = position.checked_add(e.length) else { return false; };
            position = next;
        }
        // A visible deletion always follows a read base. Matches and
        // deletions therefore have offsets in 0..len, never an edge state.
        consumed == len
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

fn sortedEvidence<'a, 'r: 'a, Bounds>(
    header: &SAMFileHeader,
    contig: &str,
    evidence: &'a [ReferenceEvidence<'r, Bounds>],
) -> HtsResult<Vec<&'a ReferenceEvidence<'r, Bounds>>> {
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
    Ok(order)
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
    let order = sortedEvidence(header, contig, evidence)?;
    let mut result: Vec<Vec<_>> = (start..=end).map(|_| Vec::new()).collect();
    walkPileups(contig, order.into_iter(), start, end, |position, column| {
        result[(position - start) as usize] = std::mem::take(column);
        Ok::<(), Failure>(())
    })?;
    Ok(result)
}

/// ReferenceConfidenceModel consumes consecutive pileups exactly once.
/// Keep the same sorted read order and fill skipped loci, but reuse one
/// column instead of keeping a second, depth-sized list at every position.
pub(crate) fn mapReferencePileups<'a, 'r: 'a, Bounds, T, E: From<Failure>>(
    header: &SAMFileHeader,
    span: &SimpleInterval,
    evidence: &'a [ReferenceEvidence<'r, Bounds>],
    mut visit: impl FnMut(usize, &[PileupElement<'a, ReferenceRead<'r, Bounds>>]) -> Result<T, E>,
) -> Result<Vec<T>, E> {
    // HeaderlessSAMRecordCoordinateComparator treats two unknown contigs
    // as tied even if their positions differ. Never assume that order is
    // monotonic if validation of the sequence dictionary was disabled.
    if (!evidence.is_empty() && header.getSequenceIndex(span.getContig()) == -1)
        || !evidence.iter().all(|entry| entry.canStream())
    {
        // GATK completes the full LIBS walk before scoring. A malformed
        // tail must win over errors or indel-cache changes at earlier loci.
        let full = getPileupsOverReference(header, span, evidence)?;
        return full.into_iter().enumerate().map(|(i, column)| visit(i, &column)).collect();
    }
    let start = span.getStart();
    let contig = span.getContig();
    let order = sortedEvidence(header, contig, evidence)?;
    let count = span.size() as usize;
    let mut result = Vec::with_capacity(count);
    walkPileups(contig, order.into_iter(), start, span.getEnd(), |position, column| {
        let offset = (position - start) as usize;
        while result.len() < offset {
            result.push(visit(result.len(), &[])?);
        }
        result.push(visit(offset, column)?);
        Ok::<(), E>(())
    })?;
    while result.len() < count {
        result.push(visit(result.len(), &[])?);
    }
    Ok(result)
}

/// LocusIteratorByState over a finalized, coordinate-ordered assembly region.
/// Deliver only nonempty columns. The consumer borrows the current column,
/// so a single allocation can serve every locus, even at high depth.
pub(crate) fn forEachCoveredPileup<'a, 'r: 'a, Bounds>(
    contig: &str,
    evidence: &'a [ReferenceEvidence<'r, Bounds>],
    mut visit: impl FnMut(i32, &[PileupElement<'a, ReferenceRead<'r, Bounds>>]) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut previous = i32::MIN;
    for entry in evidence {
        let read = entry.record;
        if read.getReferenceName() != contig || !crate::read_walker_native::mapped(read)
            || read.getReadName().is_none() || read.getAlignmentStart() < previous {
            return Err(Failure(69, "Realignment pileups require ordered mapped reads on the region contig".into()));
        }
        previous = read.getAlignmentStart();
    }
    // This LIBS constructor has no interval restriction. Use the original
    // input order for reads sharing the same alignment start.
    walkPileups(contig, evidence.iter(), i32::MIN, i32::MAX, |position, column| {
        visit(position, column.as_slice())
    })
}

fn walkPileups<'a, 'r: 'a, Bounds: 'a, E: From<Failure>>(
    contig: &str,
    reads: impl Iterator<Item = &'a ReferenceEvidence<'r, Bounds>>,
    start: i32,
    end: i32,
    mut consume: impl FnMut(i32, &mut Vec<PileupElement<'a, ReferenceRead<'r, Bounds>>>) -> Result<(), E>,
) -> Result<(), E> {
    let mut pending = reads.peekable();
    let mut active: Vec<(&'a ReferenceEvidence<'r, Bounds>, Cursor, u8)> = Vec::new();
    let mut column = Vec::new();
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
            column.clear();
            column.reserve(active.len());
        }
        for &(read, ref cursor, op) in &active {
            // This LIBS overload includes deletions but not skipped regions.
            if op == b'N' || isBaseInsideAdaptor(read.record, read.adaptorBoundary, position) {
                continue;
            }
            let (cigar, len) = read.read.alignment();
            if cursor.readOffset == -1 || cursor.readOffset == len {
                return Err(Failure(3,"java.lang.IllegalStateException: Cannot make a pileup element from an edge alignment state".into()).into());
            }
            visible = true;
            if in_span {
                column.push(PileupElement::new(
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
        if visible && in_span {
            consume(position, &mut column)?;
        }
        if visible && position > end {
            break;
        }
        position = position.wrapping_add(1);
    }
    Ok(())
}
