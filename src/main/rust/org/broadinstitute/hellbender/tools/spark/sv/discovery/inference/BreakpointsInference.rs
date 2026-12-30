//! Breakpoint positions and complete alternate haplotypes from native chimera geometry.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::computeAssociatedDistOnRead,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_breakpoint_complications::{
        copyRange, internal, interval, BreakpointComplications, ComplicationKind,
    },
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, Cigar, CigarOperator, SAMSequenceDictionary};

#[derive(Debug)]
pub struct BreakpointsInference {
    pub upstreamBreakpointRefContig: String,
    pub downstreamBreakpointRefContig: String,
    pub upstreamBreakpointRefPos: i32,
    pub downstreamBreakpointRefPos: i32,
    pub altHaplotypeSequence: Vec<u8>,
    pub complications: BreakpointComplications,
    // Runtime identity of this native alternate-array owner, not a sequence hash.
    altHaplotypeIdentity: u32,
}

fn newArrayIdentity() -> u32 {
    use std::{
        collections::hash_map::RandomState,
        hash::BuildHasher,
        sync::{
            atomic::{AtomicU32, Ordering},
            OnceLock,
        },
    };
    static NEXT: AtomicU32 = AtomicU32::new(1);
    static PROCESS_MASK: OnceLock<u32> = OnceLock::new();
    let mask = *PROCESS_MASK.get_or_init(|| RandomState::new().hash_one(0u32) as u32);
    NEXT.fetch_add(1, Ordering::Relaxed).wrapping_add(mask)
}
impl std::fmt::Display for BreakpointsInference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // The original concatenates byte[].toString(), not its sequence bytes.
        // Preserve stable text and use an opaque native identity. Cross-process
        // identity equality is intentionally not genomic/result equivalence.
        write!(
            f,
            "left: {}:{} right: {}:{} complications: {} alt seq: [B@{:x}",
            self.upstreamBreakpointRefContig,
            self.upstreamBreakpointRefPos,
            self.downstreamBreakpointRefContig,
            self.downstreamBreakpointRefPos,
            self.complications,
            self.altHaplotypeIdentity
        )
    }
}
impl Clone for BreakpointsInference {
    fn clone(&self) -> Self {
        Self {
            upstreamBreakpointRefContig: self.upstreamBreakpointRefContig.clone(),
            downstreamBreakpointRefContig: self.downstreamBreakpointRefContig.clone(),
            upstreamBreakpointRefPos: self.upstreamBreakpointRefPos,
            downstreamBreakpointRefPos: self.downstreamBreakpointRefPos,
            altHaplotypeSequence: self.altHaplotypeSequence.clone(),
            complications: self.complications.clone(),
            altHaplotypeIdentity: newArrayIdentity(),
        }
    }
}
impl PartialEq for BreakpointsInference {
    fn eq(&self, other: &Self) -> bool {
        self.upstreamBreakpointRefContig == other.upstreamBreakpointRefContig
            && self.downstreamBreakpointRefContig == other.downstreamBreakpointRefContig
            && self.upstreamBreakpointRefPos == other.upstreamBreakpointRefPos
            && self.downstreamBreakpointRefPos == other.downstreamBreakpointRefPos
            && self.altHaplotypeSequence == other.altHaplotypeSequence
            && self.complications == other.complications
    }
}
impl Eq for BreakpointsInference {}

pub fn validateInferredLocations(
    left: &SimpleInterval,
    right: &SimpleInterval,
    dict: &SAMSequenceDictionary,
    errorMessage: &str,
) -> HtsResult<()> {
    let li = dict.getSequenceIndex(left.getContig());
    let ri = dict.getSequenceIndex(right.getContig());
    if li < 0 || ri < 0 {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
    }
    // IntervalUtils.isBefore uses end < start on the same contig.
    if ri < li || (li == ri && right.getEnd() < left.getStart()) {
        return Err(internal(format!("Inferred novel adjacency reference locations have left location after right location.{errorMessage}")));
    }
    if left.getEnd()
        > dict
            .getSequence(left.getContig())
            .unwrap()
            .getSequenceLength()
    {
        return Err(internal(format!(
            "Inferred breakpoint beyond reference sequence length.{errorMessage}"
        )));
    }
    if right.getEnd()
        > dict
            .getSequence(right.getContig())
            .unwrap()
            .getSequenceLength()
    {
        return Err(internal(format!(
            "Inferred breakpoint beyond reference sequence length. {errorMessage}"
        )));
    }
    Ok(())
}

fn walk(cigar: &Cigar, start: i32, referenceDistance: i32, backward: bool) -> HtsResult<i32> {
    computeAssociatedDistOnRead(cigar, start, referenceDistance, backward)
        .map_err(|e| Failure(3, e.to_string()))
}
fn cigar(value: &str) -> HtsResult<Cigar> {
    Cigar::fromCigarString(value)
        .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
}
fn oriented(mut sequence: Vec<u8>, reverse: bool) -> Vec<u8> {
    if reverse {
        SequenceUtil::reverseComplementInPlace(&mut sequence);
    }
    sequence
}

impl BreakpointsInference {
    pub fn getLeftJustifiedBreakpoints(&self) -> HtsResult<(SimpleInterval, SimpleInterval)> {
        Ok((
            interval(
                &self.upstreamBreakpointRefContig,
                self.upstreamBreakpointRefPos,
                self.upstreamBreakpointRefPos,
            )?,
            interval(
                &self.downstreamBreakpointRefContig,
                self.downstreamBreakpointRefPos,
                self.downstreamBreakpointRefPos,
            )?,
        ))
    }
    pub fn getInferredAltHaplotypeSequence(&self) -> &[u8] {
        &self.altHaplotypeSequence
    }
    pub fn getComplications(&self) -> &BreakpointComplications {
        &self.complications
    }
    pub fn getInferenceClass(
        chimera: &SimpleChimera,
        sequence: &[u8],
        dict: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        use TypeInferredFromSimpleChimera::*;
        let kind = match chimera.inferType(dict)? {
            INTER_CHR_STRAND_SWITCH_55
            | INTER_CHR_STRAND_SWITCH_33
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER => ComplicationKind::InterChromosome,
            INTRA_CHR_REF_ORDER_SWAP => ComplicationKind::IntraChrRefOrderSwap,
            INTRA_CHR_STRAND_SWITCH_55 | INTRA_CHR_STRAND_SWITCH_33 => {
                if chimera.isCandidateInvertedDuplication()? {
                    ComplicationKind::InvertedDuplication
                } else {
                    ComplicationKind::IntraChrStrandSwitch
                }
            }
            SIMPLE_DEL | RPL | SIMPLE_INS => ComplicationKind::SimpleInsDelOrReplacement,
            SMALL_DUP_EXPANSION | DEL_DUP_CONTRACTION => {
                ComplicationKind::SmallDuplicationWithPreciseDupRange
            }
            SMALL_DUP_CPX => ComplicationKind::SmallDuplicationWithImpreciseDupRange,
        };
        let complications = BreakpointComplications::infer(
            kind,
            chimera,
            sequence,
            chimera.firstContigRegionRefSpanAfterSecond(dict)?,
        )?;
        let a = &chimera.regionWithLowerCoordOnContig;
        let b = &chimera.regionWithHigherCoordOnContig;
        let (left, right) = chimera.getCoordinateSortedRefSpans(dict)?;
        let homology = complications
            .homologyForwardStrandRep
            .encode_utf16()
            .count() as i32;
        let mut result = Self {
            upstreamBreakpointRefContig: a.referenceSpan.getContig().into(),
            downstreamBreakpointRefContig: a.referenceSpan.getContig().into(),
            upstreamBreakpointRefPos: 0,
            downstreamBreakpointRefPos: 0,
            altHaplotypeSequence: Vec::new(),
            complications,
            altHaplotypeIdentity: newArrayIdentity(),
        };
        use ComplicationKind::*;
        match kind {
            SimpleInsDelOrReplacement => {
                result.upstreamBreakpointRefPos = left.getEnd() - homology;
                result.downstreamBreakpointRefPos = right.getStart() - 1;
                result.altHaplotypeSequence = result
                    .complications
                    .insertedSequenceForwardStrandRep
                    .as_bytes()
                    .to_vec();
            }
            SmallDuplicationWithPreciseDupRange | SmallDuplicationWithImpreciseDupRange => {
                let d = chimera.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
                let dup = result
                    .complications
                    .duplication
                    .as_ref()
                    .ok_or_else(|| internal("Missing native duplication annotation"))?;
                result.upstreamBreakpointRefPos = left.getEnd() - homology;
                result.downstreamBreakpointRefPos = right.getStart() - 1;
                if result.complications.isDupContraction() {
                    if kind == SmallDuplicationWithImpreciseDupRange {
                        result.altHaplotypeSequence = oriented(
                            copyRange(sequence, d.secondAlnCtgStart - 1, d.firstAlnCtgEnd)?,
                            !chimera.isForwardStrandRepresentation,
                        );
                    }
                } else {
                    result.upstreamBreakpointRefPos -=
                        (dup.repeatNumOnCtg - dup.repeatNumOnRef) * dup.repeatUnitRefSpan.size();
                    let (start, end) = if kind == SmallDuplicationWithPreciseDupRange {
                        let indexes = if chimera.isForwardStrandRepresentation {
                            [0, 1]
                        } else {
                            [1, 0]
                        };
                        let first = cigar(&dup.cigarStringsForDupSeqOnCtg[indexes[0]])?;
                        let second = cigar(&dup.cigarStringsForDupSeqOnCtg[indexes[1]])?;
                        (
                            d.firstAlnCtgEnd - first.getReadLength(),
                            d.secondAlnCtgStart + second.getReadLength() - 1,
                        )
                    } else {
                        let offset = |c: &Cigar| {
                            c.getCigarElements()
                                .first()
                                .filter(|e| e.getOperator() == CigarOperator::HARD_CLIP)
                                .map_or(0, |e| e.getLength())
                        };
                        let c1 = &a.cigarAlong5to3DirectionOfContig;
                        let c2 = &b.cigarAlong5to3DirectionOfContig;
                        (
                            d.firstAlnCtgEnd
                                - walk(
                                    c1,
                                    d.firstAlnCtgEnd - offset(c1),
                                    -d.gapBetweenAlignRegionsOnRef,
                                    true,
                                )?,
                            d.secondAlnCtgStart
                                + walk(
                                    c2,
                                    d.secondAlnCtgStart - offset(c2),
                                    -d.gapBetweenAlignRegionsOnRef,
                                    false,
                                )?
                                - 1,
                        )
                    };
                    result.altHaplotypeSequence = oriented(
                        copyRange(sequence, start, end)?,
                        !chimera.isForwardStrandRepresentation,
                    );
                }
            }
            IntraChrStrandSwitch => {
                if chimera.strandSwitch == StrandSwitch::FORWARD_TO_REVERSE {
                    result.upstreamBreakpointRefPos = left.getEnd() - homology;
                    result.downstreamBreakpointRefPos = right.getEnd();
                } else {
                    result.upstreamBreakpointRefPos = left.getStart();
                    result.downstreamBreakpointRefPos = right.getStart() + homology;
                }
            }
            InvertedDuplication => {
                let dup =
                    result.complications.duplication.as_ref().ok_or_else(|| {
                        internal("Missing native inverted duplication annotation")
                    })?;
                result.upstreamBreakpointRefPos = dup.repeatUnitRefSpan.getStart() - 1;
                result.downstreamBreakpointRefPos = dup.repeatUnitRefSpan.getEnd();
                result.altHaplotypeSequence = extractAltHaplotypeForInvDup(chimera, sequence)?;
            }
            IntraChrRefOrderSwap => {
                result.upstreamBreakpointRefPos = left.getStart();
                result.downstreamBreakpointRefPos = right.getEnd() - homology;
            }
            InterChromosome => {
                let firstInPartner = match chimera.strandSwitch {
                    StrandSwitch::NO_SWITCH => {
                        dict.getSequenceIndex(a.referenceSpan.getContig())
                            < dict.getSequenceIndex(b.referenceSpan.getContig())
                    }
                    _ => chimera.isForwardStrandRepresentation,
                };
                let (up, down) = if firstInPartner {
                    (&a.referenceSpan, &b.referenceSpan)
                } else {
                    (&b.referenceSpan, &a.referenceSpan)
                };
                result.upstreamBreakpointRefContig = up.getContig().into();
                result.downstreamBreakpointRefContig = down.getContig().into();
                let (upPos, downPos) = match chimera.strandSwitch {
                    StrandSwitch::NO_SWITCH => {
                        if chimera.isForwardStrandRepresentation == firstInPartner {
                            (up.getEnd() - homology, down.getStart())
                        } else {
                            (up.getStart(), down.getEnd() - homology)
                        }
                    }
                    StrandSwitch::FORWARD_TO_REVERSE => (up.getEnd() - homology, down.getEnd()),
                    StrandSwitch::REVERSE_TO_FORWARD => (up.getStart(), down.getStart() + homology),
                };
                result.upstreamBreakpointRefPos = upPos;
                result.downstreamBreakpointRefPos = downPos;
            }
        }
        // The original simple indel constructor does not call this validator;
        // its getter still constructs and validates each SimpleInterval.
        if kind != SimpleInsDelOrReplacement {
            let (left, right) = result.getLeftJustifiedBreakpoints()?;
            validateInferredLocations(&left, &right, dict, &result.to_string())?;
        }
        Ok(result)
    }
}

pub fn extractAltHaplotypeForInvDup(
    chimera: &SimpleChimera,
    sequence: &[u8],
) -> HtsResult<Vec<u8>> {
    let a = &chimera.regionWithLowerCoordOnContig;
    let b = &chimera.regionWithHigherCoordOnContig;
    let (start, end, reverse) = if a.forwardStrand {
        let (alpha, omega) = (a.referenceSpan.getStart(), b.referenceSpan.getStart());
        if alpha <= omega {
            let distance = if alpha == omega {
                0
            } else {
                walk(
                    &a.cigarAlong5to3DirectionOfContig,
                    a.startInAssembledContig,
                    omega - alpha,
                    false,
                )?
            };
            (
                a.startInAssembledContig + distance - 1,
                b.endInAssembledContig,
                false,
            )
        } else {
            let distance = walk(
                &b.cigarAlong5to3DirectionOfContig,
                b.endInAssembledContig,
                alpha - omega,
                true,
            )?;
            (
                a.startInAssembledContig - 1,
                b.endInAssembledContig - distance,
                true,
            )
        }
    } else {
        let (alpha, omega) = (a.referenceSpan.getEnd(), b.referenceSpan.getEnd());
        if alpha >= omega {
            let distance = if alpha == omega {
                0
            } else {
                walk(
                    &a.cigarAlong5to3DirectionOfContig,
                    a.startInAssembledContig,
                    alpha - omega,
                    false,
                )?
            };
            (
                a.startInAssembledContig + distance - 1,
                b.endInAssembledContig,
                true,
            )
        } else {
            let distance = walk(
                &b.cigarAlong5to3DirectionOfContig,
                b.endInAssembledContig,
                omega - alpha,
                true,
            )?;
            (
                a.startInAssembledContig - 1,
                b.endInAssembledContig - distance,
                false,
            )
        }
    };
    Ok(oriented(copyRange(sequence, start, end)?, reverse))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        sv_alignment_interval::AlignmentInterval, sv_contig_alignments_modifier::AlnModType,
    };
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;

    fn dictionary() -> SAMSequenceDictionary {
        SAMSequenceDictionary::fromSequences(vec![
            SAMSequenceRecord::new("2", 1000).unwrap(),
            SAMSequenceRecord::new("1", 1000).unwrap(),
        ])
        .unwrap()
    }
    fn alignment(
        chr: &str,
        start: i32,
        end: i32,
        lo: i32,
        hi: i32,
        cigar: &str,
        forward: bool,
    ) -> AlignmentInterval {
        AlignmentInterval {
            referenceSpan: interval(chr, start, end).unwrap(),
            startInAssembledContig: lo,
            endInAssembledContig: hi,
            cigarAlong5to3DirectionOfContig: Cigar::fromCigarString(cigar).unwrap(),
            forwardStrand: forward,
            mapQual: 60,
            mismatches: 0,
            alnScore: 100,
            alnModType: AlnModType::NONE,
        }
    }
    fn infer(a: AlignmentInterval, b: AlignmentInterval, seq: &[u8]) -> BreakpointsInference {
        let dict = dictionary();
        let c = SimpleChimera::new(a, b, vec![], "synthetic".into(), "NONE".into(), &dict).unwrap();
        BreakpointsInference::getInferenceClass(&c, seq, &dict).unwrap()
    }

    #[test]
    fn insertion_both_orientations_preserves_complete_alt_and_attribute_types() {
        for (a, b, seq) in [
            (
                alignment("1", 100, 104, 1, 5, "5M9S", true),
                alignment("1", 105, 109, 10, 14, "9S5M", true),
                b"AAAAAGATTCCCCC".as_slice(),
            ),
            (
                alignment("1", 105, 109, 1, 5, "5M9S", false),
                alignment("1", 100, 104, 10, 14, "9S5M", false),
                b"GGGGGAATCTTTTT".as_slice(),
            ),
        ] {
            let r = infer(a, b, seq);
            assert_eq!(
                r.getLeftJustifiedBreakpoints().unwrap(),
                (
                    interval("1", 104, 104).unwrap(),
                    interval("1", 104, 104).unwrap()
                )
            );
            assert_eq!(r.altHaplotypeSequence, b"GATT");
            let attrs = r.complications.toVariantAttributes();
            assert_eq!(attrs.len(), 2);
            assert_eq!(
                attrs["INSSEQ"],
                crate::sv_breakpoint_complications::VariantAttribute::String("GATT".into())
            );
            assert_eq!(
                attrs["INSLEN"],
                crate::sv_breakpoint_complications::VariantAttribute::Integer(4)
            );
        }
    }

    #[test]
    fn tandem_and_inverted_duplications_keep_distinct_annotation_contracts() {
        let seq = b"AACCGGTTAACCTTAACCGG";
        let tandem = infer(
            alignment("1", 100, 109, 1, 10, "10M10S", true),
            alignment("1", 105, 114, 11, 20, "10S10M", true),
            seq,
        );
        assert_eq!(
            (
                tandem.upstreamBreakpointRefPos,
                tandem.downstreamBreakpointRefPos
            ),
            (104, 104)
        );
        assert_eq!(tandem.altHaplotypeSequence, &seq[5..15]);
        assert_eq!(
            tandem
                .complications
                .duplication
                .as_ref()
                .unwrap()
                .cigarStringsForDupSeqOnCtg,
            vec!["5M", "5M"]
        );
        assert!(tandem.complications.hasDuplicationAnnotation());
        let inverted = infer(
            alignment("1", 100, 109, 1, 10, "10M10S", true),
            alignment("1", 100, 109, 11, 20, "10S10M", false),
            seq,
        );
        assert_eq!(
            (
                inverted.upstreamBreakpointRefPos,
                inverted.downstreamBreakpointRefPos
            ),
            (99, 109)
        );
        assert_eq!(inverted.altHaplotypeSequence, seq);
        assert!(!inverted.complications.hasDuplicationAnnotation());
        assert!(inverted.complications.toVariantAttributes().is_empty());
        assert_eq!(
            inverted.complications.duplication.unwrap().strandOnCtg,
            vec![
                crate::sv_strand::Strand::POSITIVE,
                crate::sv_strand::Strand::NEGATIVE
            ]
        );
    }

    #[test]
    fn diagnostic_identity_is_stable_per_owner_and_excluded_from_value_equality() {
        let r = infer(
            alignment("1", 100, 104, 1, 5, "5M9S", true),
            alignment("1", 105, 109, 10, 14, "9S5M", true),
            b"AAAAAGATTCCCCC",
        );
        let copy = r.clone();
        assert_eq!(r, copy);
        assert_eq!(r.to_string(), r.to_string());
        assert_ne!(r.to_string(), copy.to_string());
        let expected="left: 1:104 right: 1:104 complications: homology: \tinserted sequence: GATT alt seq: [B@";
        assert!(r.to_string().starts_with(expected));
        assert!(copy.to_string().starts_with(expected));
        assert!(r.to_string()[expected.len()..]
            .chars()
            .all(|c| c.is_ascii_hexdigit()));
    }

    #[test]
    fn interchromosome_order_uses_dictionary_and_validates_each_bound() {
        let r = infer(
            alignment("1", 100, 104, 1, 5, "5M5S", true),
            alignment("2", 200, 204, 6, 10, "5S5M", true),
            b"AAAAACCCCC",
        );
        assert_eq!(
            r.getLeftJustifiedBreakpoints().unwrap(),
            (
                interval("2", 200, 200).unwrap(),
                interval("1", 104, 104).unwrap()
            )
        );
        let dict = dictionary();
        assert!(validateInferredLocations(
            &interval("1", 100, 100).unwrap(),
            &interval("2", 200, 200).unwrap(),
            &dict,
            ""
        )
        .is_err());
        assert!(validateInferredLocations(
            &interval("2", 1001, 1001).unwrap(),
            &interval("1", 100, 100).unwrap(),
            &dict,
            ""
        )
        .is_err());
        assert!(validateInferredLocations(
            &interval("2", 100, 100).unwrap(),
            &interval("1", 1001, 1001).unwrap(),
            &dict,
            ""
        )
        .is_err());
    }
}
