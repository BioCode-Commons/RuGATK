//! Split existing SAM alignments at insertions and deletions. Coordinates on
//! the read include hard clips and run in the original read's direction.
#![allow(non_camel_case_types, non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_alignment_interval::{AlignmentInterval, NO_AS, NO_NM},
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarElement, CigarOperator};
use std::fmt;

#[derive(Debug, PartialEq, Eq, Copy, Clone)]
pub enum AlnModType {
    NONE,
    UNDERGONE_OVERLAP_REMOVAL,
    EXTRACTED_FROM_LARGER_ALIGNMENT,
    FROM_SPLIT_GAPPED_ALIGNMENT,
}

impl fmt::Display for AlnModType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NONE => "O",
            Self::UNDERGONE_OVERLAP_REMOVAL => "H",
            Self::EXTRACTED_FROM_LARGER_ALIGNMENT => "E",
            Self::FROM_SPLIT_GAPPED_ALIGNMENT => "S",
        })
    }
}

#[derive(Default)]
struct GapSplitter {
    alignmentStartContig: i32,
    alignmentStartIdx: usize,
    alignmentStartRef: i32,
    alignmentEndContig: i32,
    alignmentEndIdx: usize,
    alignmentEndRef: i32,
}

impl GapSplitter {
    const NOT_SET: i32 = -1;

    fn splitGaps(mut self, oneRegion: AlignmentInterval, sensitivity: i32,
                 unclippedContigLen: i32) -> HtsResult<Vec<AlignmentInterval>> {
        let cigarElements = oneRegion.cigarAlong5to3DirectionOfContig.getCigarElements();
        let mut nElements = cigarElements.len();
        if nElements <= 1 {
            return Ok(vec![oneRegion]);
        }
        let mut contigOffset: i32 = 0;
        let mut elementIdx = 0;
        if cigarElements[0].getOperator() == CigarOperator::H {
            contigOffset = cigarElements[0].getLength();
            elementIdx += 1;
        }
        if cigarElements[nElements - 1].getOperator() == CigarOperator::H {
            nElements -= 1;
        }
        let mut refOffset = if oneRegion.forwardStrand {
            oneRegion.referenceSpan.getStart()
        } else {
            -oneRegion.referenceSpan.getEnd()
        };
        self.alignmentStartContig = Self::NOT_SET;
        let mut result = Vec::new();
        while elementIdx < nElements {
            let element = cigarElements[elementIdx];
            let op = element.getOperator();
            let len = element.getLength();
            if op.isAlignment() {
                if self.alignmentStartContig == Self::NOT_SET {
                    self.alignmentStartContig = contigOffset;
                    self.alignmentStartIdx = elementIdx;
                    self.alignmentStartRef = refOffset;
                }
                self.alignmentEndContig = contigOffset.wrapping_add(len);
                self.alignmentEndIdx = elementIdx + 1;
                self.alignmentEndRef = refOffset.wrapping_add(len);
            } else if op.isIndel() && len >= sensitivity && self.alignmentStartContig != Self::NOT_SET {
                result.push(self.grabCurrentInterval(&oneRegion, unclippedContigLen)?);
                self.alignmentStartContig = Self::NOT_SET;
            }
            if op.consumesReadBases() {
                contigOffset = contigOffset.wrapping_add(len);
            }
            if op.consumesReferenceBases() {
                refOffset = refOffset.wrapping_add(len);
            }
            elementIdx += 1;
        }
        if self.alignmentStartContig != Self::NOT_SET {
            result.push(self.grabCurrentInterval(&oneRegion, unclippedContigLen)?);
        }
        if result.len() < 2 {
            return Ok(vec![oneRegion]);
        }
        Ok(result)
    }

    // Called only after at least one M, = or X, so the trimmed block
    // cannot have a terminal insertion when checking its read length.
    fn grabCurrentInterval(&self, oneRegion: &AlignmentInterval,
                           unclippedContigLen: i32) -> HtsResult<AlignmentInterval> {
        let cigarElements = oneRegion.cigarAlong5to3DirectionOfContig.getCigarElements();
        let mut elements = Vec::with_capacity(self.alignmentEndIdx - self.alignmentStartIdx + 4);
        let initialHardClip = cigarElements[0];
        let mut initialSoftClipLen = self.alignmentStartContig;
        if initialHardClip.getOperator() == CigarOperator::H {
            elements.push(initialHardClip);
            initialSoftClipLen = initialSoftClipLen.wrapping_sub(initialHardClip.getLength());
        }
        let softClip = |length| CigarElement::new(length, CigarOperator::S).map_err(|e| Failure(3, e));
        if initialSoftClipLen > 0 {
            elements.push(softClip(initialSoftClipLen)?);
        }
        elements.extend_from_slice(&cigarElements[self.alignmentStartIdx..self.alignmentEndIdx]);
        let mut finalSoftClipLen = unclippedContigLen.wrapping_sub(self.alignmentEndContig);
        let finalHardClip = cigarElements[cigarElements.len() - 1];
        if finalHardClip.getOperator() == CigarOperator::H {
            finalSoftClipLen = finalSoftClipLen.wrapping_sub(finalHardClip.getLength());
        }
        if finalSoftClipLen > 0 {
            elements.push(softClip(finalSoftClipLen)?);
        }
        if finalHardClip.getOperator() == CigarOperator::H {
            elements.push(finalHardClip);
        }
        let (start, end) = if oneRegion.forwardStrand {
            (self.alignmentStartRef, self.alignmentEndRef.wrapping_sub(1))
        } else {
            (self.alignmentEndRef.wrapping_neg().wrapping_add(1), self.alignmentStartRef.wrapping_neg())
        };
        let refSpan = SimpleInterval::new(Some(oneRegion.referenceSpan.getContig()), start, end)
            .map_err(|e| Failure(3, e.to_string()))?;
        let cigar = Cigar::fromCigarElements(elements);
        let readStart = self.alignmentStartContig.wrapping_add(1);
        let readEnd = self.alignmentEndContig;
        AlignmentInterval::checkValidArgument(&cigar, &refSpan, readStart, readEnd)?;
        Ok(AlignmentInterval {
            referenceSpan: refSpan, startInAssembledContig: readStart,
            endInAssembledContig: readEnd, cigarAlong5to3DirectionOfContig: cigar,
            forwardStrand: oneRegion.forwardStrand, mapQual: oneRegion.mapQual,
            mismatches: NO_NM, alnScore: NO_AS, alnModType: AlnModType::FROM_SPLIT_GAPPED_ALIGNMENT,
        })
    }
}

pub fn splitGappedAlignment(
    oneRegion: AlignmentInterval, sensitivity: i32, unclippedContigLen: i32,
) -> HtsResult<Vec<AlignmentInterval>> {
    GapSplitter::default().splitGaps(oneRegion, sensitivity, unclippedContigLen)
}

/// Remove an overlap in contig coordinates. GATK clears both NM and AS on
/// this path, even though the original Java documentation mentions only NM.
pub fn clipAlignmentInterval(
    input: &AlignmentInterval,
    clipLengthOnRead: i32,
    clipFrom3PrimeEnd: bool,
) -> HtsResult<AlignmentInterval> {
    let invalid = |message: String| Failure(3, format!("java.lang.IllegalArgumentException: {message}"));
    if clipLengthOnRead < 0 {
        return Err(invalid(format!(
            "requesting negative clip length: {clipLengthOnRead} on {}",
            input.toPackedString()
        )));
    }
    if clipLengthOnRead >= input.getSizeOnRead() {
        return Err(invalid(format!(
            "input alignment to be clipped away: {}\twith clip length: {clipLengthOnRead}",
            input.toPackedString()
        )));
    }
    let (referenceSpan, cigar) =
        computeNewRefSpanAndCigar(input, clipLengthOnRead, clipFrom3PrimeEnd)?;
    let (start, end) = computeNewReadSpan(
        input.startInAssembledContig,
        input.endInAssembledContig,
        &cigar,
        clipLengthOnRead,
        clipFrom3PrimeEnd,
    )?;
    AlignmentInterval::checkValidArgument(&cigar, &referenceSpan, start, end)?;
    Ok(AlignmentInterval {
        referenceSpan,
        startInAssembledContig: start,
        endInAssembledContig: end,
        cigarAlong5to3DirectionOfContig: cigar,
        forwardStrand: input.forwardStrand,
        mapQual: input.mapQual,
        mismatches: NO_NM,
        alnScore: NO_AS,
        alnModType: AlnModType::UNDERGONE_OVERLAP_REMOVAL,
    })
}

fn computeNewReadSpan(
    start: i32, end: i32, cigar: &Cigar, length: i32, from3: bool,
) -> HtsResult<(i32, i32)> {
    use crate::{cigar_utils::{countClippedBasesForTail, countUnclippedReadBases}, tail::Tail};
    let clipped = countClippedBasesForTail(cigar, if from3 {Tail::RIGHT} else {Tail::LEFT})
        .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
    if from3 {
        let limit = countUnclippedReadBases(cigar).wrapping_sub(clipped);
        Ok((start, end.wrapping_sub(length).min(limit)))
    } else {
        Ok((start.wrapping_add(length).max(clipped.wrapping_add(1)), end))
    }
}

fn logicError(message: String) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))
}

fn computeNewRefSpanAndCigar(
    input: &AlignmentInterval, length: i32, from3: bool,
) -> HtsResult<(SimpleInterval, Cigar)> {
    use crate::cigar_utils::{buildNativeCigar, operation};
    let cigar = &input.cigarAlong5to3DirectionOfContig;
    if cigar.getCigarElements().iter().any(|e| {
        let op = e.getOperator();
        op == CigarOperator::N || op.isPadding()
    }) {
        return Err(Failure(3, format!(
            "java.lang.IllegalArgumentException: Input alignment contains padding or skip operations, which is currently unsupported: {}",
            input.toPackedString()
        )));
    }
    let (left, middle, right) = splitCigarByLeftAndRightClipping(input)?;
    let mut readBases = 0i32;
    let mut refBases = 0i32;
    let convert = |e: &CigarElement| operation(e.getOperator().enumToCharacter(), e.getLength());
    let mut replacement = Vec::with_capacity(middle.len() + 1);
    let mut scan = (0..middle.len()).map(|i|
        &middle[if from3 {middle.len()-1-i} else {i}]);
    while let Some(e) = scan.next() {
        let op = e.getOperator();
        let len = e.getLength();
        if op.consumesReadBases() {
            let total = readBases.wrapping_add(len);
            if total < length {
                readBases = total;
            } else {
                if !op.isAlignment() && op != CigarOperator::I {
                    return Err(Failure(3,format!(
                        "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Logic error, should not reach here: operation consumes read bases but is neither alignment nor insertion.\n Original cigar({cigar})\tclipLengthOnRead({length})\t{}",
                        if from3 {"clipFrom3PrimeEnd"} else {"clipFrom5PrimeEnd"}
                    )));
                }
                replacement.push(operation(b'S', length));
                let remaining = total.wrapping_sub(length);
                if remaining != 0 {
                    replacement.push(operation(if op.isAlignment() {b'M'} else {b'S'}, remaining));
                }
                replacement.extend(scan.map(convert));
                if op.isAlignment() {
                    refBases = refBases.wrapping_add(length.wrapping_sub(readBases));
                }
                break;
            }
        }
        if op.consumesReferenceBases() {
            refBases = refBases.wrapping_add(len);
        }
    }
    let context = || format!("{}\tclip length: {length}\tclip from end: {} of read",
        input.toPackedString(), if from3 {3} else {5});
    if replacement.len() < 2 {
        return Err(logicError(format!(
            "The input alignment after clipping contains no or only one operation. This indicates a logic error or too large a clipping length (whole alignment being clipped away) or invalid input cigar.\n{}",
            context()
        )));
    }
    // When a clip ends precisely at an indel, absorb a new terminal insertion
    // into the soft clip or move the reference boundary across a deletion.
    let second = replacement[1];
    if replacement[0].operator == b'S' && matches!(second.operator, b'I' | b'D') {
        if replacement.len() < 3 {
            return Err(logicError(format!(
                "After clipping, the new cigar would contain NO aligned bases (i.e. either clipped or gap or mix), This indicates a logic error or too large a clipping length (whole alignment being clipped away) or invalid input cigar.\n{}",
                context()
            )));
        }
        if second.operator == b'D' {
            refBases = refBases.wrapping_add(second.length);
        } else {
            replacement[0].length = replacement[0].length.wrapping_add(second.length);
        }
        replacement.remove(1);
    }
    if from3 {
        replacement.reverse();
    }
    let result = buildNativeCigar(left.iter().map(convert)
        .chain(replacement).chain(right.iter().map(convert)))?;
    let span = &input.referenceSpan;
    let (start,end) = if from3 == input.forwardStrand {
        (span.getStart(),span.getEnd().wrapping_sub(refBases))
    } else {
        (span.getStart().wrapping_add(refBases),span.getEnd())
    };
    let newSpan = SimpleInterval::new(Some(span.getContig()),start,end)
        .map_err(|e| Failure(3,e.to_string()))?;
    Ok((newSpan,result))
}

fn splitCigarByLeftAndRightClipping(
    input: &AlignmentInterval,
) -> HtsResult<(&[CigarElement], &[CigarElement], &[CigarElement])> {
    let elements = input.cigarAlong5to3DirectionOfContig.getCigarElements();
    let mut consumed = 0i32;
    let mut left = 0;
    let mut middle = 0;
    for e in elements {
        if consumed < input.startInAssembledContig.wrapping_sub(1) {
            left += 1;
        } else if consumed < input.endInAssembledContig {
            middle += 1;
        } else {
            break;
        }
        let op = e.getOperator();
        if op.consumesReadBases() || op == CigarOperator::H {
            consumed = consumed.wrapping_add(e.getLength());
        }
    }
    if middle == 0 {
        return Err(logicError(format!(
            "Logic error: cigar elements corresponding to alignment block is empty. {}",
            input.toPackedString()
        )));
    }
    let (prefix, rest) = elements.split_at(left);
    let (block, suffix) = rest.split_at(middle);
    Ok((prefix, block, suffix))
}
