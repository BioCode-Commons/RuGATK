//! Coordinate extension in GroundTruthReadsBuilder. The score and flow
//! generation stages are independent of constructing these intervals.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::sam_error,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{
    CigarElement, CigarOperator, SAMRecord, SAMSequenceDictionary, SAMTagValue,
};

const EXTRA_FILL_FROM_HAPLOTYPE: i32 = 50;

/// Only the locations of the original ReferenceContext and Haplotype are
/// needed here. The two output windows remain lazy until their bases are used.
pub struct ScoredHaplotype<'a> {
    pub referenceInterval: &'a SimpleInterval,
    pub haplotypeLocation: &'a SimpleInterval,
    pub clippedRef: Option<SimpleInterval>,
    pub unclippedRef: Option<SimpleInterval>,
}

impl<'a> ScoredHaplotype<'a> {
    pub fn new(referenceInterval: &'a SimpleInterval, haplotypeLocation: &'a SimpleInterval) -> Self {
        Self { referenceInterval, haplotypeLocation, clippedRef: None, unclippedRef: None }
    }
}

pub struct GroundTruthReadsBuilder {
    pub outputFlowLength: i32,
    pub haplotypeOutputPaddingSize: i32,
    pub fillSoftclippedReads: bool,
    pub fillTrimmedReads: bool,
    pub fillTrimmedReadsQ: bool,
    pub fillTrimmedReadsZ: bool,
}

impl Default for GroundTruthReadsBuilder {
    fn default() -> Self {
        Self {
            outputFlowLength: 0,
            haplotypeOutputPaddingSize: 8,
            fillSoftclippedReads: false,
            fillTrimmedReads: false,
            fillTrimmedReadsQ: false,
            fillTrimmedReadsZ: false,
        }
    }
}

impl GroundTruthReadsBuilder {
    #[inline]
    fn isStartSoftclipped(front: &CigarElement) -> bool {
        front.getOperator() == CigarOperator::S
    }

    #[inline]
    fn isEndSoftclipped(back: &CigarElement) -> bool {
        back.getOperator() == CigarOperator::S
    }

    fn shouldFillFromHaplotype(&self, read: &SAMRecord, back: &CigarElement) -> HtsResult<bool> {
        if Self::isEndSoftclipped(back) {
            return Ok(self.fillSoftclippedReads);
        }
        // FlowBasedRead.CLIPPING_TAG_NAME. Only the ASCII markers A, Q and Z
        // affect this decision, including when the tag is UTF-8 in a byte array.
        let Some(tm) = read.getAttribute("tm")
            .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?
        else {
            return Ok(true);
        };
        let has = |marker: u8| match tm {
            SAMTagValue::String(s) => s.as_bytes().contains(&marker),
            SAMTagValue::Character(c) => *c == u16::from(marker),
            SAMTagValue::ByteArray(s) => (0..s.len()).any(|i| s.get(i) == Some(marker)),
            _ => false,
        };
        Ok(!has(b'A') && ((self.fillTrimmedReads || self.fillTrimmedReadsZ) && has(b'Z')
            || (self.fillTrimmedReads || self.fillTrimmedReadsQ) && has(b'Q')))
    }

    /// The reference argument is the dictionary of the ReferenceDataSource
    /// supplying both output windows. This stage never fetches their bases.
    pub fn buildExtendedRef(
        &self,
        scoredHaplotype: &mut ScoredHaplotype<'_>,
        reference: &SAMSequenceDictionary,
        loc: &SimpleInterval,
        read: &SAMRecord,
    ) -> HtsResult<()> {
        let reverse = read.getReadNegativeStrandFlag();
        let cigar = read.getCigar().map_err(sam_error)?;
        let (Some(first), Some(last)) = (cigar.getFirstCigarElement(), cigar.getLastCigarElement())
        else {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        };
        let (front, back) = if reverse { (last, first) } else { (first, last) };
        let mut extendStart = 0i32;
        let mut extendEnd = 0i32;
        let tail = if reverse { &mut extendStart } else { &mut extendEnd };
        if self.fillSoftclippedReads && Self::isEndSoftclipped(back) {
            *tail = back.getLength();
        }
        *tail = tail.wrapping_add(self.haplotypeOutputPaddingSize);

        if self.outputFlowLength != 0 && self.shouldFillFromHaplotype(read, back)? {
            // Intentionally end - start, without the inclusive +1.
            let length = loc.getEnd().wrapping_add(extendEnd)
                .wrapping_sub(loc.getStart().wrapping_sub(extendStart));
            let delta = self.outputFlowLength.wrapping_sub(length)
                .max(0).wrapping_add(EXTRA_FILL_FROM_HAPLOTYPE);
            if reverse {
                extendStart = extendStart.wrapping_add(delta);
            } else {
                extendEnd = extendEnd.wrapping_add(delta);
            }
        }

        let skipped = scoredHaplotype.referenceInterval.size()
            .wrapping_sub(scoredHaplotype.haplotypeLocation.size());
        let head = if reverse { &mut extendEnd } else { &mut extendStart };
        *head = head.wrapping_sub(skipped);

        let contig = loc.getContig();
        let seq = reference.getSequence(contig)
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let window = |left, right| SimpleInterval::new(
            Some(contig),
            loc.getStart().wrapping_sub(left).max(seq.getStart()),
            loc.getEnd().wrapping_add(right).min(seq.getEnd()),
        ).map_err(|e| Failure(3, e.to_string()));
        if Self::isStartSoftclipped(front) {
            scoredHaplotype.clippedRef = Some(window(extendStart, extendEnd)?);
            if reverse {
                extendEnd = extendEnd.wrapping_add(front.getLength());
            } else {
                extendStart = extendStart.wrapping_add(front.getLength());
            }
        }
        scoredHaplotype.unclippedRef = Some(window(extendStart, extendEnd)?);
        Ok(())
    }
}
