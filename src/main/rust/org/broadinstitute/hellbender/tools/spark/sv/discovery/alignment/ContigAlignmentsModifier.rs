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
