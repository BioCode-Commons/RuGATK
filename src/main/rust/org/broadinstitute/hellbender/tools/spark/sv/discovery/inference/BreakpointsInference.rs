//! Left-justified reference positions for breakends and simple indels.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::computeAssociatedDistOnRead,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_breakpoint_complications::{BreakpointComplications, ComplicationType},
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMSequenceDictionary};

pub struct BreakpointsInference {
    pub(crate) left: SimpleInterval,
    pub(crate) right: SimpleInterval,
    pub(crate) complications: BreakpointComplications,
    pub(crate) altHaplotypeSequence: Option<Box<[u8]>>,
    pub(crate) event: TypeInferredFromSimpleChimera,
}

impl BreakpointsInference {
    pub fn getLeftJustifiedBreakpoints(&self) -> (&SimpleInterval, &SimpleInterval) {
        (&self.left, &self.right)
    }

    pub fn getInferredAltHaplotypeSequence(&self) -> &[u8] {
        self.altHaplotypeSequence
            .as_deref()
            .unwrap_or_else(|| self.complications.altHaplotypeSequence())
    }
    pub fn getComplications(&self) -> &BreakpointComplications {
        &self.complications
    }

    pub fn getInferenceClass(
        ca: &SimpleChimera,
        contigSequence: &[u8],
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        use TypeInferredFromSimpleChimera::*;
        let event = ca.inferType(dictionary)?;
        let kind = match event {
            INTER_CHR_STRAND_SWITCH_55
            | INTER_CHR_STRAND_SWITCH_33
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER => ComplicationType::InterChromosome,
            INTRA_CHR_REF_ORDER_SWAP => ComplicationType::IntraChrRefOrderSwap,
            INTRA_CHR_STRAND_SWITCH_55 | INTRA_CHR_STRAND_SWITCH_33 => {
                if ca.isCandidateInvertedDuplication()? {
                    return Self::invertedDuplication(ca, contigSequence, dictionary, event);
                }
                ComplicationType::IntraChrStrandSwitch
            }
            SIMPLE_DEL | SIMPLE_INS | RPL => ComplicationType::SimpleInsDelOrReplacement,
            DEL_DUP_CONTRACTION | SMALL_DUP_EXPANSION | SMALL_DUP_CPX => {
                return Self::smallDuplication(ca, contigSequence, dictionary, event);
            }
        };
        let first = &ca.regionWithLowerCoordOnContig;
        let second = &ca.regionWithHigherCoordOnContig;
        let after = ca.firstContigRegionRefSpanAfterSecond(dictionary)?;
        let complications =
            BreakpointComplications::new(kind, first, second, contigSequence, after)?;
        if matches!(event, SIMPLE_INS | RPL)
            && complications
                .getInsertedSequenceForwardStrandRep()
                .is_empty()
        {
            return Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: An identified breakpoint pair seem to suggest insertion but the inserted sequence is empty: {ca}")));
        }
        let homologyLen = complications
            .getHomologyForwardStrandRep()
            .encode_utf16()
            .count() as i32;
        let firstInPartner = if kind == ComplicationType::InterChromosome
            && ca.strandSwitch != StrandSwitch::NO_SWITCH
        {
            ca.isForwardStrandRepresentation
        } else {
            !after
        };
        let (a, b) = if firstInPartner {
            (&first.referenceSpan, &second.referenceSpan)
        } else {
            (&second.referenceSpan, &first.referenceSpan)
        };
        // All strand switches use the same two coordinate formulas after sorting.
        let (upstream, downstream) = match ca.strandSwitch {
            StrandSwitch::FORWARD_TO_REVERSE => (a.getEnd().wrapping_sub(homologyLen), b.getEnd()),
            StrandSwitch::REVERSE_TO_FORWARD => {
                (a.getStart(), b.getStart().wrapping_add(homologyLen))
            }
            StrandSwitch::NO_SWITCH if kind == ComplicationType::SimpleInsDelOrReplacement => (
                a.getEnd().wrapping_sub(homologyLen),
                b.getStart().wrapping_sub(1),
            ),
            StrandSwitch::NO_SWITCH
                if kind == ComplicationType::InterChromosome
                    && ca.isForwardStrandRepresentation == firstInPartner =>
            {
                (a.getEnd().wrapping_sub(homologyLen), b.getStart())
            }
            StrandSwitch::NO_SWITCH => (a.getStart(), b.getEnd().wrapping_sub(homologyLen)),
        };
        let locus = |c: &str, pos| {
            SimpleInterval::new(Some(c), pos, pos).map_err(|e| Failure(3, e.to_string()))
        };
        let result = Self {
            left: locus(a.getContig(), upstream)?,
            right: locus(b.getContig(), downstream)?,
            altHaplotypeSequence: None,
            complications,
            event,
        };
        result.validateInferredLocations(dictionary)?;
        Ok(result)
    }

    fn smallDuplication(
        ca: &SimpleChimera,
        seq: &[u8],
        dictionary: &SAMSequenceDictionary,
        event: TypeInferredFromSimpleChimera,
    ) -> HtsResult<Self> {
        let d = ca.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
        let after = ca.firstContigRegionRefSpanAfterSecond(dictionary)?;
        let (complications, lengths) =
            BreakpointComplications::smallDuplication(ca, seq, after, &d)?;
        let dup = complications
            .smallDuplicationDetails()
            .expect("small duplication has a repeat span");
        let first = &ca.regionWithLowerCoordOnContig;
        let second = &ca.regionWithHigherCoordOnContig;
        let (lhs, rhs) = if after {
            (&second.referenceSpan, &first.referenceSpan)
        } else {
            (&first.referenceSpan, &second.referenceSpan)
        };
        let homology = complications
            .getHomologyForwardStrandRep()
            .encode_utf16()
            .count() as i32;
        let mut left = lhs.getEnd().wrapping_sub(homology);
        let right = rhs.getStart().wrapping_sub(1);
        let rev = !ca.isForwardStrandRepresentation;
        let alt = if dup.isDupContraction() {
            if event == TypeInferredFromSimpleChimera::SMALL_DUP_CPX {
                BreakpointComplications::copyOfRange(
                    seq,
                    d.secondAlnCtgStart.wrapping_sub(1),
                    d.firstAlnCtgEnd,
                    rev,
                )?
            } else {
                Vec::new()
            }
        } else {
            left = left.wrapping_sub(dup.expansionLength());
            let [firstLength, secondLength] = if let Some(mut pair) = lengths {
                if ca.isForwardStrandRepresentation != first.forwardStrand {
                    pair.swap(0, 1);
                }
                pair
            } else {
                let distance = |cigar: &Cigar, origin: i32, backward| {
                    let clip = cigar
                        .getFirstCigarElement()
                        .filter(|e| e.getOperator() == CigarOperator::H)
                        .map_or(0, |e| e.getLength());
                    computeAssociatedDistOnRead(
                        cigar,
                        origin.wrapping_sub(clip),
                        d.gapBetweenAlignRegionsOnRef.wrapping_neg(),
                        backward,
                    )
                    .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
                };
                [
                    distance(
                        &first.cigarAlong5to3DirectionOfContig,
                        d.firstAlnCtgEnd,
                        true,
                    )?,
                    distance(
                        &second.cigarAlong5to3DirectionOfContig,
                        d.secondAlnCtgStart,
                        false,
                    )?,
                ]
            };
            BreakpointComplications::copyOfRange(
                seq,
                d.firstAlnCtgEnd.wrapping_sub(firstLength),
                d.secondAlnCtgStart
                    .wrapping_add(secondLength)
                    .wrapping_sub(1),
                rev,
            )?
        };
        let locus = |pos| {
            SimpleInterval::new(Some(first.referenceSpan.getContig()), pos, pos)
                .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
        };
        let result = Self {
            left: locus(left)?,
            right: locus(right)?,
            event,
            complications,
            altHaplotypeSequence: Some(alt.into_boxed_slice()),
        };
        result.validateInferredLocations(dictionary)?;
        Ok(result)
    }

    fn invertedDuplication(
        ca: &SimpleChimera,
        seq: &[u8],
        dictionary: &SAMSequenceDictionary,
        event: TypeInferredFromSimpleChimera,
    ) -> HtsResult<Self> {
        let first = &ca.regionWithLowerCoordOnContig;
        let second = &ca.regionWithHigherCoordOnContig;
        let complications = BreakpointComplications::invertedDuplication(
            first,
            second,
            seq,
            ca.firstContigRegionRefSpanAfterSecond(dictionary)?,
        )?;
        let repeat = complications
            .invertedDuplicationDetails()
            .expect("invertedDuplication supplies a repeat span")
            .getDupSeqRepeatUnitRefSpan();
        let locus = |p| {
            SimpleInterval::new(Some(repeat.getContig()), p, p)
                .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
        };
        let alt = Self::extractAltHaplotypeForInvDup(ca, seq)?;
        let result = Self {
            left: locus(repeat.getStart().wrapping_sub(1))?,
            right: locus(repeat.getEnd())?,
            altHaplotypeSequence: Some(alt.into_boxed_slice()),
            complications,
            event,
        };
        result.validateInferredLocations(dictionary)?;
        Ok(result)
    }

    fn extractAltHaplotypeForInvDup(ca: &SimpleChimera, seq: &[u8]) -> HtsResult<Vec<u8>> {
        let first = &ca.regionWithLowerCoordOnContig;
        let second = &ca.regionWithHigherCoordOnContig;
        // Signed distance from the first reference boundary to the second,
        // measured in the first alignment's direction on the assembled contig.
        let gap = if first.forwardStrand {
            second
                .referenceSpan
                .getStart()
                .wrapping_sub(first.referenceSpan.getStart())
        } else {
            first
                .referenceSpan
                .getEnd()
                .wrapping_sub(second.referenceSpan.getEnd())
        };
        let mut start = first.startInAssembledContig.wrapping_sub(1);
        let mut end = second.endInAssembledContig;
        if gap != 0 {
            let (alignment, origin) = if gap > 0 {
                (first, first.startInAssembledContig)
            } else {
                (second, end)
            };
            let distance = computeAssociatedDistOnRead(
                &alignment.cigarAlong5to3DirectionOfContig,
                origin,
                gap.wrapping_abs(),
                gap < 0,
            )
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
            if gap > 0 {
                start = start.wrapping_add(distance);
            } else {
                end = end.wrapping_sub(distance);
            }
        }
        BreakpointComplications::copyOfRange(seq, start, end, first.forwardStrand == (gap < 0))
    }

    fn validateInferredLocations(&self, dictionary: &SAMSequenceDictionary) -> HtsResult<()> {
        let invalid = |message: &str| {
            Failure(3, format!(
            "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: {message}left: {}:{} right: {}:{} complications: {}",
            self.left.getContig(), self.left.getStart(), self.right.getContig(), self.right.getStart(), self.complications
        ))
        };
        let l = dictionary.getSequenceIndex(self.left.getContig());
        let r = dictionary.getSequenceIndex(self.right.getContig());
        if r < l || (l == r && self.right.getEnd() < self.left.getStart()) {
            return Err(invalid("Inferred novel adjacency reference locations have left location after right location."));
        }
        for (index, locus) in [(l, &self.left), (r, &self.right)] {
            let record = dictionary
                .getSequenceByIndex(index)
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            if locus.getEnd() > record.getSequenceLength() {
                return Err(invalid(
                    "Inferred breakpoint beyond reference sequence length.",
                ));
            }
        }
        Ok(())
    }
}
