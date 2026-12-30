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

fn invalidClip(message: impl fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
fn clipFailure(message: impl fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}

/// Split by query position, including terminal hard clips in the query coordinate system.
pub fn splitCigarByLeftAndRightClipping(
    input: &AlignmentInterval,
) -> HtsResult<(&[CigarElement], &[CigarElement], &[CigarElement])> {
    let all = input.cigarAlong5to3DirectionOfContig.getCigarElements();
    let mut offset = 0_i32;
    let (mut left, mut through) = (0, 0);
    for elem in all {
        if offset < input.startInAssembledContig - 1 {
            left += 1;
        }
        if offset < input.endInAssembledContig {
            through += 1;
        }
        let op = elem.getOperator();
        if op.consumesReadBases() || op == CigarOperator::H {
            offset = offset.wrapping_add(elem.getLength());
        }
    }
    if through <= left {
        return Err(clipFailure(format!(
            "Logic error: cigar elements corresponding to alignment block is empty. {}",
            input.toPackedString()
        )));
    }
    Ok((&all[..left], &all[left..through], &all[through..]))
}

/// Keep terminal clips and consume the requested number of query bases from one end.
/// A newly exposed deletion changes only the reference span, while an exposed
/// insertion must be absorbed into the soft clip.
pub fn computeNewRefSpanAndCigar(
    input: &AlignmentInterval,
    amount: i32,
    fromEnd: bool,
) -> HtsResult<(SimpleInterval, Cigar)> {
    use crate::{cigar_builder::CigarBuilder, cigar_utils::operation};
    if input
        .cigarAlong5to3DirectionOfContig
        .getCigarElements()
        .iter()
        .any(|e| matches!(e.getOperator(), CigarOperator::N | CigarOperator::P))
    {
        return Err(invalidClip(format!("Input alignment contains padding or skip operations, which is currently unsupported: {}",input.toPackedString())));
    }
    let (left, mid, right) = splitCigarByLeftAndRightClipping(input)?;
    let mut ordered = mid.to_vec();
    if fromEnd {
        ordered.reverse();
    }
    let mut consumed = 0_i32;
    let mut shift = 0_i32;
    let mut kept = Vec::new();
    let element = |len, op| CigarElement::new(len, op).map_err(invalidClip);
    for (i, ce) in ordered.iter().enumerate() {
        let op = ce.getOperator();
        let length = ce.getLength();
        if op.consumesReadBases() {
            let total = consumed.wrapping_add(length);
            if total >= amount {
                if !op.isAlignment() && op != CigarOperator::I {
                    let end = if fromEnd { "3" } else { "5" };
                    return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Logic error, should not reach here: operation consumes read bases but is neither alignment nor insertion.\n Original cigar({})\tclipLengthOnRead({amount})\tclipFrom{end}PrimeEnd",input.cigarAlong5to3DirectionOfContig.toString())));
                }
                kept.push(element(amount, CigarOperator::S)?);
                if total != amount {
                    kept.push(element(
                        total - amount,
                        if op.isAlignment() {
                            CigarOperator::M
                        } else {
                            CigarOperator::S
                        },
                    )?);
                }
                kept.extend_from_slice(&ordered[i + 1..]);
                if op.isAlignment() {
                    shift = shift.wrapping_add(amount - consumed);
                }
                break;
            }
            consumed = total;
        }
        if op.consumesReferenceBases() {
            shift = shift.wrapping_add(length);
        }
    }
    let context = || {
        format!(
            "{}\tclip length: {amount}\tclip from end: {} of read",
            input.toPackedString(),
            if fromEnd { 3 } else { 5 }
        )
    };
    if kept.len() < 2 {
        return Err(clipFailure(format!("The input alignment after clipping contains no or only one operation. This indicates a logic error or too large a clipping length (whole alignment being clipped away) or invalid input cigar.\n{}",context())));
    }
    if kept[1].getOperator().isIndel() {
        if kept.len() < 3 {
            return Err(clipFailure(format!("After clipping, the new cigar would contain NO aligned bases (i.e. either clipped or gap or mix), This indicates a logic error or too large a clipping length (whole alignment being clipped away) or invalid input cigar.\n{}",context())));
        }
        let next = kept.remove(1);
        if next.getOperator() == CigarOperator::D {
            shift = shift.wrapping_add(next.getLength());
        } else {
            kept[0] = element(amount.wrapping_add(next.getLength()), CigarOperator::S)?;
        }
    }
    if fromEnd {
        kept.reverse();
    }
    let mut builder = CigarBuilder::new(true);
    for elem in left.iter().chain(&kept).chain(right) {
        builder.add(operation(
            elem.getOperator().enumToCharacter(),
            elem.getLength(),
        ))?;
    }
    let elements = builder
        .make()?
        .into_iter()
        .map(|x| {
            element(
                x.length,
                CigarOperator::characterToEnum(i32::from(x.operator)).map_err(invalidClip)?,
            )
        })
        .collect::<HtsResult<Vec<_>>>()?;
    let r = &input.referenceSpan;
    let (start, end) = if fromEnd == input.forwardStrand {
        (r.getStart(), r.getEnd().wrapping_sub(shift))
    } else {
        (r.getStart().wrapping_add(shift), r.getEnd())
    };
    let loc = SimpleInterval::new(Some(r.getContig()), start, end)
        .map_err(|e| Failure(3, e.to_string()))?;
    Ok((loc, Cigar::fromCigarElements(elements)))
}
pub fn clipAlignmentInterval(
    input: &AlignmentInterval,
    amount: i32,
    fromEnd: bool,
) -> HtsResult<AlignmentInterval> {
    use crate::{
        cigar_utils::{countClippedBasesForTail, countUnclippedReadBases},
        tail::Tail,
    };
    if amount < 0 {
        return Err(invalidClip(format!(
            "requesting negative clip length: {amount} on {}",
            input.toPackedString()
        )));
    }
    if amount >= input.getSizeOnRead() {
        return Err(invalidClip(format!(
            "input alignment to be clipped away: {}\twith clip length: {amount}",
            input.toPackedString()
        )));
    }
    let (referenceSpan, cigar) = computeNewRefSpanAndCigar(input, amount, fromEnd)?;
    let mut start = input.startInAssembledContig;
    let mut end = input.endInAssembledContig;
    let n = countClippedBasesForTail(&cigar, if fromEnd { Tail::RIGHT } else { Tail::LEFT })
        .map_err(|e| Failure(3, e.to_string()))?;
    if fromEnd {
        end = end
            .wrapping_sub(amount)
            .min(countUnclippedReadBases(&cigar).wrapping_sub(n));
    } else {
        start = start.wrapping_add(amount).max(n.wrapping_add(1));
    }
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
