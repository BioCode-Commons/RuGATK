//! Pairwise alignment geometry on the input and the reference.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::hasIncompletePictureFromTwoAlignments,
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::{cmp::Ordering, fmt};

const SPLIT_PAIR_MIN_ALIGNMENT_LENGTH: i32 = 30;
const SPLIT_PAIR_MIN_ALIGNMENT_MQ: i32 = 20;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimpleChimera {
    pub sourceContigName: String,
    pub regionWithLowerCoordOnContig: AlignmentInterval,
    pub regionWithHigherCoordOnContig: AlignmentInterval,
    pub strandSwitch: StrandSwitch,
    pub isForwardStrandRepresentation: bool,
    pub insertionMappings: Vec<String>,
    pub goodNonCanonicalMappingSATag: String,
}

fn compareContigs(first: &SimpleInterval, second: &SimpleInterval, dict: &SAMSequenceDictionary)
    -> HtsResult<Ordering>
{
    let i = dict.getSequenceIndex(first.getContig());
    let j = dict.getSequenceIndex(second.getContig());
    if i < 0 || j < 0 {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
    }
    Ok(i.cmp(&j))
}

impl SimpleChimera {
    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        use rupicard_jdk::java::lang::j_str::JStr;
        let step = |a: i32, b: i32| a.wrapping_mul(31).wrapping_add(b);
        let string = |s: &str| JStr::from(s).hashCode();
        let list = self.insertionMappings.iter().fold(1, |h, s| step(h, string(s)));
        [
            self.regionWithLowerCoordOnContig.hashCodeWithOperatorHashes(hashes),
            self.regionWithHigherCoordOnContig.hashCodeWithOperatorHashes(hashes),
            self.strandSwitch as i32,
            i32::from(self.isForwardStrandRepresentation),
            list,
            string(&self.goodNonCanonicalMappingSATag),
        ].into_iter().fold(string(&self.sourceContigName), step)
    }

    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }

    pub fn new(
        regionWithLowerCoordOnContig: AlignmentInterval,
        regionWithHigherCoordOnContig: AlignmentInterval,
        insertionMappings: Vec<String>,
        sourceContigName: String,
        goodNonCanonicalMappingSATag: String,
        referenceDictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let first = &regionWithLowerCoordOnContig;
        let second = &regionWithHigherCoordOnContig;
        let strandSwitch = Self::determineStrandSwitch(first, second);
        let isForwardStrandRepresentation = Self::isForwardStrandRepresentation(
            first, second, strandSwitch, referenceDictionary,
        )?;
        Ok(Self {
            sourceContigName, regionWithLowerCoordOnContig, regionWithHigherCoordOnContig,
            strandSwitch, isForwardStrandRepresentation, insertionMappings, goodNonCanonicalMappingSATag,
        })
    }

    pub fn splitPairStrongEnoughEvidenceForCA(one: &AlignmentInterval, two: &AlignmentInterval) -> bool {
        one.mapQual >= SPLIT_PAIR_MIN_ALIGNMENT_MQ && two.mapQual >= SPLIT_PAIR_MIN_ALIGNMENT_MQ
            && one.getSizeOnRead().min(two.getSizeOnRead()) >= SPLIT_PAIR_MIN_ALIGNMENT_LENGTH
    }

    pub fn isForwardStrandRepresentation(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        strandSwitch: StrandSwitch,
        referenceDictionary: &SAMSequenceDictionary,
    ) -> HtsResult<bool> {
        let a = &first.referenceSpan;
        let b = &second.referenceSpan;
        if strandSwitch == StrandSwitch::NO_SWITCH {
            return Ok(first.forwardStrand);
        }
        if a.getContig() != b.getContig() {
            return Ok(compareContigs(a, b, referenceDictionary)?.is_lt());
        }
        Ok(if strandSwitch == StrandSwitch::FORWARD_TO_REVERSE {
            a.getEnd() < b.getEnd()
        } else {
            a.getStart() < b.getStart()
        })
    }

    pub fn determineStrandSwitch(first: &AlignmentInterval, second: &AlignmentInterval) -> StrandSwitch {
        if first.forwardStrand == second.forwardStrand {
            StrandSwitch::NO_SWITCH
        } else if first.forwardStrand {
            StrandSwitch::FORWARD_TO_REVERSE
        } else {
            StrandSwitch::REVERSE_TO_FORWARD
        }
    }

    pub fn firstContigRegionRefSpanAfterSecond(&self, dict: &SAMSequenceDictionary)
        -> HtsResult<bool>
    {
        let a = &self.regionWithLowerCoordOnContig.referenceSpan;
        let b = &self.regionWithHigherCoordOnContig.referenceSpan;
        Ok(compareContigs(a, b, dict)?.then_with(|| a.getStart().cmp(&b.getStart()))
            .then_with(|| a.getEnd().cmp(&b.getEnd())).is_gt())
    }

    pub fn getCoordinateSortedRefSpans(&self, dict: &SAMSequenceDictionary)
        -> HtsResult<(&SimpleInterval, &SimpleInterval)>
    {
        let a = &self.regionWithLowerCoordOnContig.referenceSpan;
        let b = &self.regionWithHigherCoordOnContig.referenceSpan;
        Ok(if self.firstContigRegionRefSpanAfterSecond(dict)? { (b, a) } else { (a, b) })
    }

    pub fn inferType(&self, dict: &SAMSequenceDictionary) -> HtsResult<TypeInferredFromSimpleChimera> {
        use StrandSwitch::*;
        use TypeInferredFromSimpleChimera::*;
        if self.isCandidateSimpleTranslocation() {
            if self.regionWithLowerCoordOnContig.referenceSpan.getContig()
                == self.regionWithHigherCoordOnContig.referenceSpan.getContig()
            {
                return Ok(INTRA_CHR_REF_ORDER_SWAP);
            }
            return Ok(match self.strandSwitch {
                FORWARD_TO_REVERSE => INTER_CHR_STRAND_SWITCH_55,
                REVERSE_TO_FORWARD => INTER_CHR_STRAND_SWITCH_33,
                NO_SWITCH if self.isForwardStrandRepresentation != self.firstContigRegionRefSpanAfterSecond(dict)? =>
                    INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER,
                NO_SWITCH => INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER,
            });
        }
        match self.strandSwitch {
            FORWARD_TO_REVERSE => return Ok(INTRA_CHR_STRAND_SWITCH_55),
            REVERSE_TO_FORWARD => return Ok(INTRA_CHR_STRAND_SWITCH_33),
            NO_SWITCH => {}
        }
        let d = self.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
        let dr = d.gapBetweenAlignRegionsOnRef;
        let dc = d.gapBetweenAlignRegionsOnCtg;
        if dr > 0 {
            Ok(if dc <= 0 { SIMPLE_DEL } else { RPL })
        } else if dr < 0 {
            Ok(if dc >= 0 { SMALL_DUP_EXPANSION } else { SMALL_DUP_CPX })
        } else if dc > 0 {
            Ok(SIMPLE_INS)
        } else if dc < 0 {
            Ok(DEL_DUP_CONTRACTION)
        } else {
            Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Detected badly parsed chimeric alignment for identifying SV breakpoints; no rearrangement found: {self}")))
        }
    }

    pub fn isNeitherIncompleteNorSimpleTranslocation(&self) -> bool {
        !self.hasIncompletePicture() && !self.candidateWithCompletePicture()
    }

    pub fn isCandidateSimpleTranslocation(&self) -> bool {
        !self.hasIncompletePicture() && self.candidateWithCompletePicture()
    }

    fn candidateWithCompletePicture(&self) -> bool {
        let first = &self.regionWithLowerCoordOnContig;
        let a = &first.referenceSpan;
        let b = &self.regionWithHigherCoordOnContig.referenceSpan;
        if a.getContig() != b.getContig() {
            return true;
        }
        if self.strandSwitch != StrandSwitch::NO_SWITCH {
            return false;
        }
        if first.forwardStrand {
            a.getStart() > b.getEnd()
        } else {
            b.getStart() > a.getEnd()
        }
    }

    fn hasIncompletePicture(&self) -> bool {
        hasIncompletePictureFromTwoAlignments(
            &self.regionWithLowerCoordOnContig, &self.regionWithHigherCoordOnContig,
        )
    }

    pub fn isCandidateInvertedDuplication(&self) -> HtsResult<bool> {
        let a = &self.regionWithLowerCoordOnContig;
        let b = &self.regionWithHigherCoordOnContig;
        if a.forwardStrand == b.forwardStrand {
            return Ok(false);
        }
        Ok(AlignmentInterval::overlapOnRefSpan(a, b)?.wrapping_mul(2)
            > a.getSizeOnRead().min(b.getSizeOnRead()))
    }

    pub fn getDistancesBetweenAlignmentsOnRefAndOnRead(&self)
        -> HtsResult<DistancesBetweenAlignmentsOnRefAndOnRead>
    {
        if !self.isNeitherIncompleteNorSimpleTranslocation() || self.strandSwitch != StrandSwitch::NO_SWITCH {
            return Err(Failure(3, format!("java.lang.UnsupportedOperationException: Assumption that the simple chimera is neither incomplete picture nor simple translocation is violated.\n{self}")));
        }
        let first = &self.regionWithLowerCoordOnContig;
        let second = &self.regionWithHigherCoordOnContig;
        let (left, right) = if self.isForwardStrandRepresentation {
            (&first.referenceSpan, &second.referenceSpan)
        } else {
            (&second.referenceSpan, &first.referenceSpan)
        };
        let r1e = left.getEnd();
        let r2b = right.getStart();
        let c1e = first.endInAssembledContig;
        let c2b = second.startInAssembledContig;
        Ok(DistancesBetweenAlignmentsOnRefAndOnRead {
            gapBetweenAlignRegionsOnRef: r2b.wrapping_sub(r1e).wrapping_sub(1),
            gapBetweenAlignRegionsOnCtg: c2b.wrapping_sub(c1e).wrapping_sub(1),
            leftAlnRefEnd: r1e,
            rightAlnRefStart: r2b,
            firstAlnCtgEnd: c1e,
            secondAlnCtgStart: c2b,
        })
    }
}

impl fmt::Display for SimpleChimera {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SimpleChimera{{sourceContigName='{}', regionWithLowerCoordOnContig={}, regionWithHigherCoordOnContig={}, strandSwitch={:?}, isForwardStrandRepresentation={}, insertionMappings=[{}], goodNonCanonicalMappingSATag='{}'}}",
            self.sourceContigName, self.regionWithLowerCoordOnContig, self.regionWithHigherCoordOnContig,
            self.strandSwitch, self.isForwardStrandRepresentation, self.insertionMappings.join(", "),
            self.goodNonCanonicalMappingSATag)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct DistancesBetweenAlignmentsOnRefAndOnRead {
    pub gapBetweenAlignRegionsOnRef: i32,
    pub gapBetweenAlignRegionsOnCtg: i32,
    pub leftAlnRefEnd: i32,
    pub rightAlnRefStart: i32,
    pub firstAlnCtgEnd: i32,
    pub secondAlnCtgStart: i32,
}

impl DistancesBetweenAlignmentsOnRefAndOnRead {
    pub fn hashCode(&self) -> i32 {
        [self.gapBetweenAlignRegionsOnCtg, self.leftAlnRefEnd, self.rightAlnRefStart,
         self.firstAlnCtgEnd, self.secondAlnCtgStart]
            .into_iter().fold(self.gapBetweenAlignRegionsOnRef, |h, value| {
                h.wrapping_mul(31).wrapping_add(value)
            })
    }
}

impl fmt::Display for DistancesBetweenAlignmentsOnRefAndOnRead {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "DistancesBetweenAlignmentsOnRefAndOnRead{{gapBetweenAlignRegionsOnRef={}, gapBetweenAlignRegionsOnCtg={}, leftAlnRefEnd={}, rightAlnRefStart={}, firstAlnCtgEnd={}, secondAlnCtgStart={}}}",
            self.gapBetweenAlignRegionsOnRef, self.gapBetweenAlignRegionsOnCtg,
            self.leftAlnRefEnd, self.rightAlnRefStart, self.firstAlnCtgEnd, self.secondAlnCtgStart)
    }
}
