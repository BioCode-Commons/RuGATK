//! Native complication inference corresponding to GATK 4.7.0.0.
//! Subtype identity is explicit; no JVM or external variant caller is used.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::invertCigar,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    sv_alignment_interval::AlignmentInterval,
    sv_simple_chimera::SimpleChimera,
    sv_strand::Strand,
};
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarElement};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ComplicationKind {
    SimpleInsDelOrReplacement,
    SmallDuplicationWithPreciseDupRange,
    SmallDuplicationWithImpreciseDupRange,
    IntraChrStrandSwitch,
    InvertedDuplication,
    IntraChrRefOrderSwap,
    InterChromosome,
}
impl ComplicationKind {
    pub fn className(self) -> &'static str {
        match self {
            Self::SimpleInsDelOrReplacement => "SimpleInsDelOrReplacementBreakpointComplications",
            Self::SmallDuplicationWithPreciseDupRange => {
                "SmallDuplicationWithPreciseDupRangeBreakpointComplications"
            }
            Self::SmallDuplicationWithImpreciseDupRange => {
                "SmallDuplicationWithImpreciseDupRangeBreakpointComplications"
            }
            Self::IntraChrStrandSwitch => "IntraChrStrandSwitchBreakpointComplications",
            Self::InvertedDuplication => "InvertedDuplicationBreakpointComplications",
            Self::IntraChrRefOrderSwap => "IntraChrRefOrderSwapBreakpointComplications",
            Self::InterChromosome => "InterChromosomeBreakpointComplications",
        }
    }
}

pub use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DuplicationAnnotation {
    pub repeatUnitRefSpan: SimpleInterval,
    pub repeatNumOnRef: i32,
    pub repeatNumOnCtg: i32,
    pub strandOnRef: Vec<Strand>,
    pub strandOnCtg: Vec<Strand>,
    pub cigarStringsForDupSeqOnCtg: Vec<String>,
    pub impreciseAffectedRefRange: Option<SimpleInterval>,
    pub invertedTransInsertionRefSpan: Option<SimpleInterval>,
    pub annotationFromOptimization: bool,
}

#[derive(Clone, Debug)]
pub struct BreakpointComplications {
    pub kind: ComplicationKind,
    pub homologyForwardStrandRep: String,
    pub insertedSequenceForwardStrandRep: String,
    pub duplication: Option<DuplicationAnnotation>,
}

pub(crate) fn internal(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: {message}"))
}
pub(crate) fn interval(contig: &str, start: i32, end: i32) -> HtsResult<SimpleInterval> {
    SimpleInterval::new(Some(contig), start, end).map_err(|e| Failure(3, e.to_string()))
}

/// Arrays.copyOfRange semantics: the upper bound may extend beyond the array,
/// in which case the returned tail is zero-filled; the lower bound may not.
pub(crate) fn copyRange(sequence: &[u8], start: i32, end: i32) -> HtsResult<Vec<u8>> {
    if start > end {
        return Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: {start} > {end}"),
        ));
    }
    if start < 0 || start as usize > sequence.len() {
        return Err(Failure(
            3,
            "java.lang.ArrayIndexOutOfBoundsException: invalid sequence range".into(),
        ));
    }
    let mut result = vec![0; (end as i64 - start as i64) as usize];
    let available = result.len().min(sequence.len() - start as usize);
    result[..available].copy_from_slice(&sequence[start as usize..start as usize + available]);
    Ok(result)
}

fn orient(
    mut sequence: Vec<u8>,
    first: &AlignmentInterval,
    second: &AlignmentInterval,
    firstAfterSecond: bool,
) -> String {
    let reverse = if first.forwardStrand == second.forwardStrand {
        !first.forwardStrand
    } else {
        firstAfterSecond == first.forwardStrand
    };
    if reverse {
        SequenceUtil::reverseComplementInPlace(&mut sequence);
    }
    String::from_utf8_lossy(&sequence).into_owned()
}

pub fn inferHomology(
    first: &AlignmentInterval,
    second: &AlignmentInterval,
    sequence: &[u8],
    firstAfterSecond: bool,
) -> HtsResult<String> {
    if first.endInAssembledContig >= second.startInAssembledContig {
        Ok(orient(
            copyRange(
                sequence,
                second.startInAssembledContig - 1,
                first.endInAssembledContig,
            )?,
            first,
            second,
            firstAfterSecond,
        ))
    } else {
        Ok(String::new())
    }
}
pub fn inferInsertedSequence(
    first: &AlignmentInterval,
    second: &AlignmentInterval,
    sequence: &[u8],
    firstAfterSecond: bool,
) -> HtsResult<String> {
    if first.endInAssembledContig < second.startInAssembledContig - 1 {
        Ok(orient(
            copyRange(
                sequence,
                first.endInAssembledContig,
                second.startInAssembledContig - 1,
            )?,
            first,
            second,
            firstAfterSecond,
        ))
    } else {
        Ok(String::new())
    }
}

impl BreakpointComplications {
    pub fn fromSequences(kind: ComplicationKind, homology: String, inserted: String) -> Self {
        Self {
            kind,
            homologyForwardStrandRep: homology,
            insertedSequenceForwardStrandRep: inserted,
            duplication: None,
        }
    }
    pub fn getHomologyForwardStrandRep(&self) -> &str {
        &self.homologyForwardStrandRep
    }
    pub fn getInsertedSequenceForwardStrandRep(&self) -> &str {
        &self.insertedSequenceForwardStrandRep
    }
    pub fn hasDuplicationAnnotation(&self) -> bool {
        // The original inverted-duplication subtype inherits the base method;
        // it does not expose the tandem-duplication annotation override.
        matches!(
            self.kind,
            ComplicationKind::SmallDuplicationWithPreciseDupRange
                | ComplicationKind::SmallDuplicationWithImpreciseDupRange
        )
    }
    pub fn isDupContraction(&self) -> bool {
        self.duplication
            .as_ref()
            .is_some_and(|d| d.repeatNumOnRef > d.repeatNumOnCtg)
    }
    pub fn toVariantAttributes(&self) -> BTreeMap<String, VariantAttribute> {
        use VariantAttribute::{Integer, String as Text};
        let mut result = BTreeMap::new();
        for (sequence, key, length) in [
            (&self.insertedSequenceForwardStrandRep, "INSSEQ", "INSLEN"),
            (&self.homologyForwardStrandRep, "HOMSEQ", "HOMLEN"),
        ] {
            if !sequence.is_empty() {
                result.insert(key.into(), Text(sequence.clone()));
                result.insert(
                    length.into(),
                    Integer(sequence.encode_utf16().count() as i32),
                );
            }
        }
        if self.hasDuplicationAnnotation() {
            if let Some(d) = &self.duplication {
                result.insert(
                    "DUP_REPEAT_UNIT_REF_SPAN".into(),
                    Text(d.repeatUnitRefSpan.to_string()),
                );
                result.insert(
                    "DUP_NUM".into(),
                    Text(format!("{},{}", d.repeatNumOnRef, d.repeatNumOnCtg)),
                );
                result.insert(
                    "DUP_ORIENTATIONS".into(),
                    Text(d.strandOnCtg.iter().map(|s| s.encodeAsString()).collect()),
                );
                result.insert(
                    if d.repeatNumOnRef < d.repeatNumOnCtg {
                        "EXPANSION"
                    } else {
                        "CONTRACTION"
                    }
                    .into(),
                    Text(String::new()),
                );
                if self.kind == ComplicationKind::SmallDuplicationWithPreciseDupRange
                    && !d.cigarStringsForDupSeqOnCtg.is_empty()
                {
                    result.insert(
                        "DUP_SEQ_CIGARS".into(),
                        Text(d.cigarStringsForDupSeqOnCtg.join(",")),
                    );
                }
                if let Some(affected) = &d.impreciseAffectedRefRange {
                    result.insert("DUP_ANNOTATIONS_IMPRECISE".into(), Text(String::new()));
                    result.insert(
                        "DUP_IMPRECISE_AFFECTED_RANGE".into(),
                        Text(affected.to_string()),
                    );
                }
            }
        }
        result
    }

    pub fn infer(
        kind: ComplicationKind,
        chimera: &SimpleChimera,
        sequence: &[u8],
        firstAfterSecond: bool,
    ) -> HtsResult<Self> {
        use ComplicationKind::*;
        let a = &chimera.regionWithLowerCoordOnContig;
        let b = &chimera.regionWithHigherCoordOnContig;
        let mut result = Self::fromSequences(kind, String::new(), String::new());
        match kind {
            SimpleInsDelOrReplacement => {
                let d = chimera.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
                if d.gapBetweenAlignRegionsOnRef > 0 {
                    if d.gapBetweenAlignRegionsOnCtg >= 0 {
                        result.insertedSequenceForwardStrandRep =
                            inferInsertedSequence(a, b, sequence, firstAfterSecond)?;
                    } else {
                        result.homologyForwardStrandRep =
                            inferHomology(a, b, sequence, firstAfterSecond)?;
                    }
                } else if d.gapBetweenAlignRegionsOnRef == 0 && d.gapBetweenAlignRegionsOnCtg > 0 {
                    result.insertedSequenceForwardStrandRep =
                        inferInsertedSequence(a, b, sequence, firstAfterSecond)?;
                } else {
                    return Err(internal(format!("Inferring breakpoint complications with the wrong unit: using simple ins-del unit for simple chimera:\n{chimera}")));
                }
                if d.gapBetweenAlignRegionsOnCtg > 0
                    && result.insertedSequenceForwardStrandRep.is_empty()
                {
                    return Err(internal(format!("An identified breakpoint pair seem to suggest insertion but the inserted sequence is empty: {chimera}")));
                }
            }
            IntraChrStrandSwitch | IntraChrRefOrderSwap | InterChromosome => {
                result.homologyForwardStrandRep = inferHomology(a, b, sequence, firstAfterSecond)?;
                result.insertedSequenceForwardStrandRep =
                    inferInsertedSequence(a, b, sequence, firstAfterSecond)?;
            }
            SmallDuplicationWithPreciseDupRange => {
                let d = chimera.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
                let contig = a.referenceSpan.getContig();
                let mut duplication;
                if d.gapBetweenAlignRegionsOnRef < 0 && d.gapBetweenAlignRegionsOnCtg >= 0 {
                    result.insertedSequenceForwardStrandRep =
                        inferInsertedSequence(a, b, sequence, firstAfterSecond)?;
                    duplication = DuplicationAnnotation::new(
                        interval(contig, d.rightAlnRefStart, d.leftAlnRefEnd)?,
                        1,
                        2,
                    );
                    let mut cigars = [
                        extractCigarForTandupExpansion(a, d.leftAlnRefEnd, d.rightAlnRefStart)?,
                        extractCigarForTandupExpansion(b, d.leftAlnRefEnd, d.rightAlnRefStart)?,
                    ];
                    if !a.forwardStrand {
                        cigars = [invertCigar(&cigars[1]), invertCigar(&cigars[0])];
                    }
                    duplication.cigarStringsForDupSeqOnCtg =
                        cigars.iter().map(Cigar::toString).collect();
                } else if d.gapBetweenAlignRegionsOnRef == 0 && d.gapBetweenAlignRegionsOnCtg < 0 {
                    result.homologyForwardStrandRep =
                        inferHomology(a, b, sequence, firstAfterSecond)?;
                    duplication = DuplicationAnnotation::new(
                        interval(
                            contig,
                            d.leftAlnRefEnd - (d.firstAlnCtgEnd - d.secondAlnCtgStart),
                            d.leftAlnRefEnd,
                        )?,
                        2,
                        1,
                    );
                } else {
                    let message = if d.gapBetweenAlignRegionsOnRef > 0 {
                        "a simple deletion but complication being resolve for small duplication. "
                    } else if d.gapBetweenAlignRegionsOnRef < 0 {
                        "complex duplication but complication being resolved for simple small duplication. "
                    } else if d.gapBetweenAlignRegionsOnCtg > 0 {
                        "an insertion but complication being resolve for small duplication. "
                    } else {
                        return Err(internal(format!("Detected badly parsed chimeric alignment for identifying SV breakpoints; no rearrangement found: {chimera}")));
                    };
                    return Err(internal(format!("Simple chimera being sent down the wrong path, where the signature indicates {message}\n{chimera}")));
                }
                result.duplication = Some(duplication);
            }
            SmallDuplicationWithImpreciseDupRange => {
                let d = chimera.getDistancesBetweenAlignmentsOnRefAndOnRead()?;
                if d.gapBetweenAlignRegionsOnRef >= 0 || d.gapBetweenAlignRegionsOnCtg >= 0 {
                    let message = if d.gapBetweenAlignRegionsOnRef > 0 {
                        "a simple deletion but complication being resolve for small duplication. "
                    } else {
                        "simple duplication but complication being resolved for complex small duplication. "
                    };
                    return Err(internal(format!("Simple chimera being sent down the wrong path, where the signature indicates {message}\n{chimera}")));
                }
                let repeat = TandemRepeatStructure::infer(
                    d.gapBetweenAlignRegionsOnRef,
                    d.gapBetweenAlignRegionsOnCtg,
                );
                let expansion = d.gapBetweenAlignRegionsOnRef < d.gapBetweenAlignRegionsOnCtg;
                let start = d.leftAlnRefEnd
                    - repeat.pseudoHomologyLen
                    - repeat.repeatedSeqLen * repeat.lowerRepeatNumberEstimate
                    + 1;
                let unit = interval(
                    a.referenceSpan.getContig(),
                    start,
                    start + repeat.repeatedSeqLen - 1,
                )?;
                let (reference, contig) = if expansion {
                    (
                        repeat.lowerRepeatNumberEstimate,
                        repeat.higherRepeatNumberEstimate,
                    )
                } else {
                    (
                        repeat.higherRepeatNumberEstimate,
                        repeat.lowerRepeatNumberEstimate,
                    )
                };
                let mut duplication = DuplicationAnnotation::new(unit, reference, contig);
                duplication.impreciseAffectedRefRange = Some(if expansion {
                    interval(
                        a.referenceSpan.getContig(),
                        d.rightAlnRefStart,
                        d.leftAlnRefEnd,
                    )?
                } else {
                    interval(
                        a.referenceSpan.getContig(),
                        d.rightAlnRefStart - repeat.repeatedSeqLen,
                        d.leftAlnRefEnd + repeat.repeatedSeqLen,
                    )?
                });
                result.homologyForwardStrandRep = inferHomology(a, b, sequence, firstAfterSecond)?;
                result.duplication = Some(duplication);
            }
            InvertedDuplication => {
                result.insertedSequenceForwardStrandRep =
                    inferInsertedSequence(a, b, sequence, firstAfterSecond)?;
                let jumpStart = if a.forwardStrand {
                    a.referenceSpan.getEnd()
                } else {
                    a.referenceSpan.getStart()
                };
                let jumpLanding = if b.forwardStrand {
                    b.referenceSpan.getStart()
                } else {
                    b.referenceSpan.getEnd()
                };
                let (start, end, trans, strands) = if a.forwardStrand {
                    let (alpha, omega) = (a.referenceSpan.getStart(), b.referenceSpan.getStart());
                    (
                        alpha.max(omega),
                        jumpStart.min(jumpLanding),
                        (alpha <= omega && jumpStart < jumpLanding)
                            || (alpha > omega && jumpLanding < jumpStart),
                        vec![Strand::POSITIVE, Strand::NEGATIVE],
                    )
                } else {
                    let (alpha, omega) = (a.referenceSpan.getEnd(), b.referenceSpan.getEnd());
                    (
                        jumpStart.max(jumpLanding),
                        alpha.min(omega),
                        (alpha >= omega && jumpLanding < jumpStart)
                            || (alpha < omega && jumpStart < jumpLanding),
                        vec![Strand::NEGATIVE, Strand::POSITIVE],
                    )
                };
                let mut duplication = DuplicationAnnotation::new(
                    interval(a.referenceSpan.getContig(), start, end)?,
                    1,
                    2,
                );
                duplication.strandOnCtg = strands;
                if trans {
                    duplication.invertedTransInsertionRefSpan = Some(interval(
                        a.referenceSpan.getContig(),
                        jumpStart.min(jumpLanding) + 1,
                        jumpStart.max(jumpLanding),
                    )?);
                }
                result.duplication = Some(duplication);
            }
        }
        Ok(result)
    }
}

impl std::fmt::Display for BreakpointComplications {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "homology: {}\tinserted sequence: {}",
            self.homologyForwardStrandRep, self.insertedSequenceForwardStrandRep
        )?;
        let Some(d) = &self.duplication else {
            return Ok(());
        };
        let strands = |s: &[Strand]| {
            format!(
                "[{}]",
                s.iter()
                    .map(|x| x.encodeAsString())
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        };
        write!(f, "\ttandem duplication repeat unit ref span: {}\tref repeat num: {}\tctg repeat num: {}\tdupSeqStrandOnRef: {}\tdupSeqStrandOnCtg: {}\t",
            d.repeatUnitRefSpan, d.repeatNumOnRef, d.repeatNumOnCtg, strands(&d.strandOnRef), strands(&d.strandOnCtg))?;
        match self.kind {
            ComplicationKind::SmallDuplicationWithPreciseDupRange => {
                write!(f, "\tprecise cigarStringsForDupSeqOnCtg:\t")?;
                if !d.cigarStringsForDupSeqOnCtg.is_empty() { write!(f, "[{}]", d.cigarStringsForDupSeqOnCtg.join(", "))?; }
            }
            ComplicationKind::SmallDuplicationWithImpreciseDupRange => write!(f, "\timprecise:")?,
            ComplicationKind::InvertedDuplication => write!(f, "cigarStringsForDupSeqOnCtg: [{}]\ttandupAnnotationIsFromSimpleOptimization: {}\tinvertedTransInsertionRefSpan: {}",
                d.cigarStringsForDupSeqOnCtg.join(", "), d.annotationFromOptimization,
                d.invertedTransInsertionRefSpan.as_ref().map_or(String::new(), |v| v.to_string()))?,
            _ => {}
        }
        Ok(())
    }
}

impl DuplicationAnnotation {
    fn new(repeatUnitRefSpan: SimpleInterval, repeatNumOnRef: i32, repeatNumOnCtg: i32) -> Self {
        Self {
            repeatUnitRefSpan,
            repeatNumOnRef,
            repeatNumOnCtg,
            strandOnRef: vec![Strand::POSITIVE; repeatNumOnRef as usize],
            strandOnCtg: vec![Strand::POSITIVE; repeatNumOnCtg as usize],
            cigarStringsForDupSeqOnCtg: Vec::new(),
            impreciseAffectedRefRange: None,
            invertedTransInsertionRefSpan: None,
            annotationFromOptimization: false,
        }
    }
}

pub fn extractCigarForTandupExpansion(
    region: &AlignmentInterval,
    firstRefEnd: i32,
    secondRefStart: i32,
) -> HtsResult<Cigar> {
    let forward = region.forwardStrand;
    let mut refPos = if forward {
        region.referenceSpan.getStart()
    } else {
        region.referenceSpan.getEnd()
    };
    let mut initiated = false;
    let mut result = Vec::new();
    for element in region.cigarAlong5to3DirectionOfContig.getCigarElements() {
        let op = element.getOperator();
        if op.isClipping() {
            continue;
        }
        let length = element.getLength();
        if op.consumesReferenceBases() {
            refPos += if forward { length } else { -length };
        }
        let offset = if forward {
            refPos - secondRefStart
        } else {
            firstRefEnd - refPos
        };
        let overshoot = if forward {
            refPos - firstRefEnd - 1
        } else {
            secondRefStart - refPos - 1
        };
        if offset > 0 {
            let kept = if overshoot <= 0 {
                if initiated {
                    length
                } else {
                    offset
                }
            } else {
                length - overshoot
            };
            result.push(
                CigarElement::new(kept, op)
                    .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?,
            );
            if overshoot > 0 {
                break;
            }
            initiated = true;
        }
    }
    Ok(Cigar::fromCigarElements(result))
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct TandemRepeatStructure {
    pub lowerRepeatNumberEstimate: i32,
    pub higherRepeatNumberEstimate: i32,
    pub repeatedSeqLen: i32,
    pub pseudoHomologyLen: i32,
}
impl TandemRepeatStructure {
    pub fn infer(referenceGap: i32, contigGap: i32) -> Self {
        let (lowerOverlap, higherOverlap) = if referenceGap < contigGap {
            (referenceGap.wrapping_abs(), contigGap.wrapping_abs())
        } else {
            (contigGap.wrapping_abs(), referenceGap.wrapping_abs())
        };
        let mut result = Self {
            lowerRepeatNumberEstimate: 0,
            higherRepeatNumberEstimate: 0,
            repeatedSeqLen: 0,
            pseudoHomologyLen: 0,
        };
        let mut bestError = f64::MAX;
        // Preserve the original search order and strict tie rule. MAX_LOWER_CN
        // is exclusive in the pinned implementation.
        for lower in 1..10 {
            for higher in lower + 1..=2 * lower {
                let bound = if higher == 2 * lower {
                    lowerOverlap
                } else {
                    higherOverlap
                };
                for length in 2..=bound {
                    for homology in 0..length {
                        let d1 = (2 * lower - higher) * length + homology;
                        let d2 = lower * length + homology;
                        let error = (higherOverlap - d1)
                            .wrapping_abs()
                            .wrapping_add((lowerOverlap - d2).wrapping_abs())
                            as f64;
                        if error < bestError {
                            bestError = error;
                            result = Self {
                                lowerRepeatNumberEstimate: lower,
                                higherRepeatNumberEstimate: higher,
                                repeatedSeqLen: length,
                                pseudoHomologyLen: homology,
                            };
                        }
                        if bestError < 1.0 {
                            return result;
                        }
                    }
                }
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_contig_alignments_modifier::AlnModType;

    fn alignment(
        start: i32,
        end: i32,
        readStart: i32,
        readEnd: i32,
        cigar: &str,
        forward: bool,
    ) -> AlignmentInterval {
        AlignmentInterval {
            referenceSpan: interval("1", start, end).unwrap(),
            startInAssembledContig: readStart,
            endInAssembledContig: readEnd,
            cigarAlong5to3DirectionOfContig: Cigar::fromCigarString(cigar).unwrap(),
            forwardStrand: forward,
            mapQual: 60,
            mismatches: 0,
            alnScore: 100,
            alnModType: AlnModType::NONE,
        }
    }

    #[test]
    fn upstream_gapped_tandem_repeat_cigars_both_orientations() {
        // Fixed original test: testExtractCigarAndAltSeqForSimpleTandup_complicated.
        let a = alignment(1000001, 1000125, 16, 90, "5H10S15M20D25M30D35M260S5H", true);
        let b = alignment(
            1000041,
            1000145,
            191,
            345,
            "5H185S45M30I55M20I5M10S5H",
            true,
        );
        assert_eq!(
            extractCigarForTandupExpansion(&a, 1000125, 1000041)
                .unwrap()
                .toString(),
            "20M30D35M"
        );
        assert_eq!(
            extractCigarForTandupExpansion(&b, 1000125, 1000041)
                .unwrap()
                .toString(),
            "45M30I40M"
        );
        for (mut region, expected) in [(b, "45M30I40M"), (a, "20M30D35M")] {
            region.forwardStrand = false;
            region.cigarAlong5to3DirectionOfContig =
                invertCigar(&region.cigarAlong5to3DirectionOfContig);
            assert_eq!(
                invertCigar(&extractCigarForTandupExpansion(&region, 1000125, 1000041).unwrap())
                    .toString(),
                expected
            );
        }
    }

    #[test]
    fn repeat_search_resolves_pseudohomology_and_preserves_ties() {
        // The 96-base repeat with 13-base pseudo-homology is the original
        // TandemRepeatStructure documentation example, not a derived expectation.
        let expected = TandemRepeatStructure {
            lowerRepeatNumberEstimate: 1,
            higherRepeatNumberEstimate: 2,
            repeatedSeqLen: 96,
            pseudoHomologyLen: 13,
        };
        assert_eq!(TandemRepeatStructure::infer(-109, -13), expected);
        assert_eq!(TandemRepeatStructure::infer(-13, -109), expected);
        assert_eq!(
            TandemRepeatStructure::infer(-4, -2),
            TandemRepeatStructure {
                lowerRepeatNumberEstimate: 2,
                higherRepeatNumberEstimate: 3,
                repeatedSeqLen: 2,
                pseudoHomologyLen: 0
            }
        );
    }

    #[test]
    fn sequence_orientation_and_java_array_range_boundaries() {
        let a = alignment(100, 104, 1, 5, "5M9S", true);
        let mut b = alignment(200, 204, 10, 14, "9S5M", true);
        assert_eq!(
            inferInsertedSequence(&a, &b, b"AAAAAGATTCCCCC", false).unwrap(),
            "GATT"
        );
        b.forwardStrand = false;
        assert_eq!(
            inferInsertedSequence(&a, &b, b"AAAAAGATTCCCCC", true).unwrap(),
            "AATC"
        );
        assert_eq!(
            inferInsertedSequence(&a, &b, b"AAAAAGATTCCCCC", false).unwrap(),
            "GATT"
        );
        assert_eq!(copyRange(b"AC", 1, 4).unwrap(), vec![b'C', 0, 0]);
        assert!(copyRange(b"AC", -1, 1).is_err());
        assert!(copyRange(b"AC", 3, 4).is_err());
        assert!(copyRange(b"AC", 2, 1).is_err());
    }
}

// Concrete complication serializer payloads. Kryo class/reference markers belong
// to the enclosing stream, as in AlignedAssembly's existing native codec.
fn stringHash(value: &str) -> i32 {
    value.encode_utf16().fold(0i32, |h, unit| {
        h.wrapping_mul(31).wrapping_add(i32::from(unit))
    })
}
fn combineHash(hash: i32, value: i32) -> i32 {
    hash.wrapping_mul(31).wrapping_add(value)
}
fn stringListHash(values: &[String]) -> i32 {
    values
        .iter()
        .fold(1, |h, value| combineHash(h, stringHash(value)))
}
fn missingDuplication() -> Failure {
    Failure(
        3,
        "java.lang.NullPointerException: Missing duplication annotation".into(),
    )
}
impl PartialEq for BreakpointComplications {
    fn eq(&self, other: &Self) -> bool {
        if self.kind != other.kind
            || self.homologyForwardStrandRep != other.homologyForwardStrandRep
            || self.insertedSequenceForwardStrandRep != other.insertedSequenceForwardStrandRep
        {
            return false;
        }
        use ComplicationKind::*;
        match self.kind {
            SimpleInsDelOrReplacement
            | IntraChrStrandSwitch
            | IntraChrRefOrderSwap
            | InterChromosome => true,
            SmallDuplicationWithPreciseDupRange
            | SmallDuplicationWithImpreciseDupRange
            | InvertedDuplication => match (&self.duplication, &other.duplication) {
                (None, None) => true,
                (Some(a), Some(b)) => {
                    a.repeatUnitRefSpan == b.repeatUnitRefSpan
                        && a.repeatNumOnRef == b.repeatNumOnRef
                        && a.repeatNumOnCtg == b.repeatNumOnCtg
                        && a.strandOnRef == b.strandOnRef
                        && a.strandOnCtg == b.strandOnCtg
                        && match self.kind {
                            SmallDuplicationWithPreciseDupRange => {
                                a.cigarStringsForDupSeqOnCtg == b.cigarStringsForDupSeqOnCtg
                            }
                            SmallDuplicationWithImpreciseDupRange => {
                                a.impreciseAffectedRefRange == b.impreciseAffectedRefRange
                            }
                            InvertedDuplication => {
                                a.cigarStringsForDupSeqOnCtg == b.cigarStringsForDupSeqOnCtg
                                    && a.annotationFromOptimization == b.annotationFromOptimization
                                    && a.invertedTransInsertionRefSpan
                                        == b.invertedTransInsertionRefSpan
                            }
                            _ => unreachable!(),
                        }
                }
                _ => false,
            },
        }
    }
}
impl Eq for BreakpointComplications {}

impl BreakpointComplications {
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }

    /// Original stable Java value hash. Invalid native duplication states are
    /// returned as errors rather than unwrapping or fabricating a value.
    pub fn hashCode(&self) -> HtsResult<i32> {
        use ComplicationKind::*;
        let mut h = combineHash(
            stringHash(&self.homologyForwardStrandRep),
            stringHash(&self.insertedSequenceForwardStrandRep),
        );
        if !matches!(
            self.kind,
            SmallDuplicationWithPreciseDupRange
                | SmallDuplicationWithImpreciseDupRange
                | InvertedDuplication
        ) {
            return Ok(h);
        }
        let d = self.duplication.as_ref().ok_or_else(missingDuplication)?;
        h = combineHash(h, d.repeatUnitRefSpan.hashCode());
        h = combineHash(h, d.repeatNumOnRef);
        h = combineHash(h, d.repeatNumOnCtg);
        for strand in d.strandOnRef.iter().chain(&d.strandOnCtg) {
            h = combineHash(h, *strand as i32);
        }
        match self.kind {
            SmallDuplicationWithPreciseDupRange => {
                h = combineHash(h, stringListHash(&d.cigarStringsForDupSeqOnCtg))
            }
            SmallDuplicationWithImpreciseDupRange => {
                h = combineHash(
                    h,
                    d.impreciseAffectedRefRange
                        .as_ref()
                        .ok_or_else(missingDuplication)?
                        .hashCode(),
                )
            }
            InvertedDuplication => {
                h = combineHash(h, stringListHash(&d.cigarStringsForDupSeqOnCtg));
                h = combineHash(h, i32::from(d.annotationFromOptimization));
                h = combineHash(
                    h,
                    d.invertedTransInsertionRefSpan
                        .as_ref()
                        .map_or(0, SimpleInterval::hashCode),
                );
            }
            _ => {}
        }
        Ok(h)
    }

    pub fn serialize(&self, writer: &mut impl std::io::Write) -> HtsResult<()> {
        use crate::{sv_aligned_assembly::javaLength, sv_read_metadata::KryoOutput};
        let io = |e: std::io::Error| Failure(3, e.to_string());
        let mut out = KryoOutput::new(writer);
        out.writeString(Some(&self.homologyForwardStrandRep))
            .map_err(io)?;
        out.writeString(Some(&self.insertedSequenceForwardStrandRep))
            .map_err(io)?;
        use ComplicationKind::*;
        if matches!(
            self.kind,
            SmallDuplicationWithPreciseDupRange
                | SmallDuplicationWithImpreciseDupRange
                | InvertedDuplication
        ) {
            let d = self.duplication.as_ref().ok_or_else(missingDuplication)?;
            writeInterval(&mut out, &d.repeatUnitRefSpan).map_err(io)?;
            out.writeInt(d.repeatNumOnRef).map_err(io)?;
            out.writeInt(d.repeatNumOnCtg).map_err(io)?;
            for strand in d.strandOnRef.iter().chain(&d.strandOnCtg) {
                out.writeInt(*strand as i32).map_err(io)?;
            }
            if matches!(
                self.kind,
                SmallDuplicationWithPreciseDupRange | InvertedDuplication
            ) {
                out.writeInt(javaLength(d.cigarStringsForDupSeqOnCtg.len()).map_err(io)?)
                    .map_err(io)?;
                for value in &d.cigarStringsForDupSeqOnCtg {
                    out.writeString(Some(value)).map_err(io)?;
                }
            }
            if self.kind == SmallDuplicationWithImpreciseDupRange {
                writeInterval(
                    &mut out,
                    d.impreciseAffectedRefRange
                        .as_ref()
                        .ok_or_else(missingDuplication)?,
                )
                .map_err(io)?;
            }
            if self.kind == InvertedDuplication {
                out.writeBytes(&[
                    u8::from(d.annotationFromOptimization),
                    u8::from(d.invertedTransInsertionRefSpan.is_some()),
                ])
                .map_err(io)?;
                if let Some(span) = &d.invertedTransInsertionRefSpan {
                    writeInterval(&mut out, span).map_err(io)?;
                }
            }
        }
        out.flush().map_err(io)
    }

    /// Read exactly one concrete Serializer payload. The caller supplies the
    /// concrete type selected by the enclosing stream; no type tag is invented.
    /// Native strings represent non-null, well-formed Unicode values.
    pub fn deserialize(kind: ComplicationKind, input: &mut impl std::io::Read) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{fixed, readCount, readInt};
        let mut result =
            Self::fromSequences(kind, complicationString(input)?, complicationString(input)?);
        use ComplicationKind::*;
        if matches!(
            kind,
            SmallDuplicationWithPreciseDupRange
                | SmallDuplicationWithImpreciseDupRange
                | InvertedDuplication
        ) {
            let repeatUnitRefSpan = readInterval(input)?;
            let repeatNumOnRef = readInt(input)?;
            let repeatNumOnCtg = readInt(input)?;
            let strandOnRef = readStrands(input, repeatNumOnRef)?;
            let strandOnCtg = readStrands(input, repeatNumOnCtg)?;
            let mut cigarStringsForDupSeqOnCtg = Vec::new();
            if matches!(
                kind,
                SmallDuplicationWithPreciseDupRange | InvertedDuplication
            ) {
                let count = readCount(input)?;
                for _ in 0..count {
                    cigarStringsForDupSeqOnCtg.push(complicationString(input)?);
                }
            }
            let impreciseAffectedRefRange = if kind == SmallDuplicationWithImpreciseDupRange {
                Some(readInterval(input)?)
            } else {
                None
            };
            let mut annotationFromOptimization = false;
            let mut invertedTransInsertionRefSpan = None;
            if kind == InvertedDuplication {
                annotationFromOptimization = fixed::<1>(input)?[0] == 1;
                if fixed::<1>(input)?[0] == 1 {
                    invertedTransInsertionRefSpan = Some(readInterval(input)?);
                }
            }
            result.duplication = Some(DuplicationAnnotation {
                repeatUnitRefSpan,
                repeatNumOnRef,
                repeatNumOnCtg,
                strandOnRef,
                strandOnCtg,
                cigarStringsForDupSeqOnCtg,
                impreciseAffectedRefRange,
                invertedTransInsertionRefSpan,
                annotationFromOptimization,
            });
        }
        Ok(result)
    }
}
fn writeInterval<W: std::io::Write>(
    out: &mut crate::sv_read_metadata::KryoOutput<W>,
    span: &SimpleInterval,
) -> std::io::Result<()> {
    out.writeString(Some(span.getContig()))?;
    out.writeInt(span.getStart())?;
    out.writeInt(span.getEnd())
}
fn complicationString(input: &mut impl std::io::Read) -> HtsResult<String> {
    crate::sam_record_serializer::readString(input)?.ok_or_else(|| {
        Failure(
            69,
            "Null complication strings require a nullable value representation".into(),
        )
    })
}
fn readInterval(input: &mut impl std::io::Read) -> HtsResult<SimpleInterval> {
    use crate::sv_aligned_assembly::readInt;
    let contig = complicationString(input)?;
    interval(&contig, readInt(input)?, readInt(input)?)
}
fn readStrands(input: &mut impl std::io::Read, count: i32) -> HtsResult<Vec<Strand>> {
    let count = usize::try_from(count).map_err(|_| {
        Failure(
            3,
            format!("java.lang.IllegalArgumentException: Illegal Capacity: {count}"),
        )
    })?;
    let mut result = Vec::with_capacity(count.min(128));
    for _ in 0..count {
        result.push(match crate::sv_aligned_assembly::readInt(input)? {
            0 => Strand::POSITIVE,
            1 => Strand::NEGATIVE,
            n => return Err(Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {n} out of bounds for length 2"))),
        });
    }
    Ok(result)
}

pub struct Serializer;
impl Serializer {
    pub fn write(
        output: &mut impl std::io::Write,
        value: &BreakpointComplications,
    ) -> HtsResult<()> {
        value.serialize(output)
    }
    pub fn read(
        kind: ComplicationKind,
        input: &mut impl std::io::Read,
    ) -> HtsResult<BreakpointComplications> {
        BreakpointComplications::deserialize(kind, input)
    }
}

#[cfg(test)]
mod codec_tests {
    use super::*;
    use std::io::Cursor;
    fn sample(kind: ComplicationKind) -> BreakpointComplications {
        let mut value = BreakpointComplications::fromSequences(kind, "AC".into(), "GT".into());
        value.duplication = Some(DuplicationAnnotation {
            repeatUnitRefSpan: interval("chr1", 10, 20).unwrap(),
            repeatNumOnRef: 1,
            repeatNumOnCtg: 2,
            strandOnRef: vec![Strand::POSITIVE],
            strandOnCtg: vec![Strand::POSITIVE, Strand::NEGATIVE],
            cigarStringsForDupSeqOnCtg: vec!["11M".into(), "5M1I5M".into()],
            impreciseAffectedRefRange: Some(interval("chr1", 8, 24).unwrap()),
            invertedTransInsertionRefSpan: Some(interval("chr1", 21, 30).unwrap()),
            annotationFromOptimization: true,
        });
        value
    }
    #[test]
    fn literal_base_payload_and_stable_hash() {
        let value = BreakpointComplications::fromSequences(
            ComplicationKind::SimpleInsDelOrReplacement,
            "AC".into(),
            "GT".into(),
        );
        let mut bytes = Vec::new();
        value.serialize(&mut bytes).unwrap();
        assert_eq!(bytes, [65, 195, 71, 212]);
        assert_eq!(value.hashCode().unwrap(), 66827);
        assert_eq!(
            BreakpointComplications::deserialize(value.kind, &mut Cursor::new(&bytes)).unwrap(),
            value
        );
        assert!(value.equals(Some(&value)));
        assert!(!value.equals(None));
    }
    #[test]
    fn subtype_owned_fields_control_equality_and_hash() {
        use ComplicationKind::*;
        let precise = sample(SmallDuplicationWithPreciseDupRange);
        let mut other = precise.clone();
        other
            .duplication
            .as_mut()
            .unwrap()
            .annotationFromOptimization = false;
        other
            .duplication
            .as_mut()
            .unwrap()
            .invertedTransInsertionRefSpan = None;
        other
            .duplication
            .as_mut()
            .unwrap()
            .impreciseAffectedRefRange = None;
        assert_eq!(precise, other);
        assert_eq!(precise.hashCode().unwrap(), other.hashCode().unwrap());
        other
            .duplication
            .as_mut()
            .unwrap()
            .cigarStringsForDupSeqOnCtg[0] = "10M1I".into();
        assert_ne!(precise, other);
        let imprecise = sample(SmallDuplicationWithImpreciseDupRange);
        other = imprecise.clone();
        other
            .duplication
            .as_mut()
            .unwrap()
            .cigarStringsForDupSeqOnCtg
            .clear();
        assert_eq!(imprecise, other);
        assert_eq!(imprecise.hashCode().unwrap(), other.hashCode().unwrap());
        other
            .duplication
            .as_mut()
            .unwrap()
            .impreciseAffectedRefRange = Some(interval("chr1", 9, 24).unwrap());
        assert_ne!(imprecise, other);
        let inverted = sample(InvertedDuplication);
        other = inverted.clone();
        other
            .duplication
            .as_mut()
            .unwrap()
            .annotationFromOptimization = false;
        assert_ne!(inverted, other);
        let a =
            BreakpointComplications::fromSequences(IntraChrStrandSwitch, "A".into(), "C".into());
        let b = BreakpointComplications::fromSequences(InterChromosome, "A".into(), "C".into());
        assert_ne!(a, b);
        assert_eq!(a.hashCode().unwrap(), b.hashCode().unwrap());
    }
    #[test]
    fn every_concrete_payload_roundtrips_with_trailing_bytes_unconsumed() {
        use ComplicationKind::*;
        for kind in [
            SimpleInsDelOrReplacement,
            SmallDuplicationWithPreciseDupRange,
            SmallDuplicationWithImpreciseDupRange,
            IntraChrStrandSwitch,
            InvertedDuplication,
            IntraChrRefOrderSwap,
            InterChromosome,
        ] {
            let mut value = sample(kind);
            value.homologyForwardStrandRep = "Ångström🧬\0".repeat(600);
            let mut bytes = Vec::new();
            value.serialize(&mut bytes).unwrap();
            let end = bytes.len();
            bytes.extend([9, 8, 7]);
            let mut input = Cursor::new(bytes);
            let decoded = BreakpointComplications::deserialize(kind, &mut input).unwrap();
            assert_eq!(input.position() as usize, end);
            assert_eq!(decoded, value);
            assert_eq!(decoded.hashCode().unwrap(), value.hashCode().unwrap());
        }
    }
    #[test]
    fn truncated_payload_and_invalid_strand_are_rejected_without_panics() {
        let value = sample(ComplicationKind::SmallDuplicationWithPreciseDupRange);
        let mut bytes = Vec::new();
        value.serialize(&mut bytes).unwrap();
        for end in 0..bytes.len() {
            let error =
                BreakpointComplications::deserialize(value.kind, &mut Cursor::new(&bytes[..end]))
                    .unwrap_err();
            assert_eq!(
                error.1,
                "com.esotericsoftware.kryo.KryoException: Buffer underflow."
            );
        }
        // Two two-byte strings, a four-byte ASCII contig and four fixed ints.
        bytes[24..28].copy_from_slice(&7i32.to_be_bytes());
        let error =
            BreakpointComplications::deserialize(value.kind, &mut Cursor::new(&bytes)).unwrap_err();
        assert_eq!(
            error.1,
            "java.lang.ArrayIndexOutOfBoundsException: Index 7 out of bounds for length 2"
        );
    }
}

/// Lossless concrete serializer values, including Java null and UTF-16 strings.
/// The inference API continues to use non-null Unicode strings; conversion back
/// to that API is explicit and fallible. Class/reference frames are external.
pub mod wire {
    use super::{
        interval, missingDuplication, BreakpointComplications, ComplicationKind,
        DuplicationAnnotation,
    };
    use crate::{
        failure::{Failure, HtsResult},
        sv_read_metadata::KryoOutput,
        sv_strand::Strand,
    };
    use std::io::{self, Read, Write};
    pub type JavaString = Option<Vec<u16>>;

    /// Mirrors Kryo Input's configured capacity check before primitive reads.
    /// No capacity is inferred from a generic stream's remaining byte count.
    pub struct Input<R> {
        inner: R,
        capacity: usize,
    }
    impl<R> Input<R> {
        pub fn new(inner: R, capacity: usize) -> Self {
            Self { inner, capacity }
        }
        pub fn get_ref(&self) -> &R {
            &self.inner
        }
        pub fn into_inner(self) -> R {
            self.inner
        }
    }
    impl<R: Read> Read for Input<R> {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            if bytes.len() > self.capacity {
                return Err(io::Error::new(io::ErrorKind::Other, format!(
                "com.esotericsoftware.kryo.KryoException: Buffer too small: capacity: {}, required: {}", self.capacity, bytes.len())));
            }
            self.inner.read(bytes)
        }
    }
    #[derive(Clone, Debug, Eq, PartialEq)]
    pub struct Interval {
        pub contig: Vec<u16>,
        pub start: i32,
        pub end: i32,
    }
    impl Interval {
        fn from_native(value: &crate::simple_interval::SimpleInterval) -> Self {
            Self {
                contig: value.getContig().encode_utf16().collect(),
                start: value.getStart(),
                end: value.getEnd(),
            }
        }
        fn hashCode(&self) -> i32 {
            mix(mix(self.start, self.end), units_hash(&self.contig))
        }
    }
    #[derive(Clone, Debug, Eq, PartialEq)]
    pub struct Duplication {
        pub span: Interval,
        pub referenceCopies: i32,
        pub contigCopies: i32,
        pub referenceStrands: Vec<Strand>,
        pub contigStrands: Vec<Strand>,
        pub cigars: Vec<JavaString>,
        pub imprecise: Option<Interval>,
        pub optimized: bool,
        pub transInsertion: Option<Interval>,
    }
    #[derive(Clone, Debug)]
    pub struct Value {
        pub kind: ComplicationKind,
        pub homology: JavaString,
        pub inserted: JavaString,
        pub duplication: Option<Duplication>,
    }
    fn mix(h: i32, v: i32) -> i32 {
        h.wrapping_mul(31).wrapping_add(v)
    }
    fn units_hash(v: &[u16]) -> i32 {
        v.iter().fold(0, |h, c| mix(h, i32::from(*c)))
    }
    fn null_string(method: &str, field: &str) -> Failure {
        Failure(3, format!(
        "java.lang.NullPointerException: Cannot invoke \"String.{method}\" because \"this.{field}\" is null"))
    }
    fn has_dup(kind: ComplicationKind) -> bool {
        matches!(
            kind,
            ComplicationKind::SmallDuplicationWithPreciseDupRange
                | ComplicationKind::SmallDuplicationWithImpreciseDupRange
                | ComplicationKind::InvertedDuplication
        )
    }
    fn text(value: &[u16]) -> String {
        // Java's UTF-8 encoder uses '?' for an unpaired surrogate. This is only
        // for diagnostics; stored units and serialized bytes stay lossless.
        char::decode_utf16(value.iter().copied())
            .map(|c| c.unwrap_or('?'))
            .collect()
    }
    fn native_string(value: &JavaString) -> HtsResult<String> {
        value.as_ref().and_then(|s| String::from_utf16(s).ok()).ok_or_else(|| Failure(69,
            "A null or unpaired UTF-16 wire string cannot be converted to a native inference string".into()))
    }
    fn native_interval(v: &Interval) -> HtsResult<crate::simple_interval::SimpleInterval> {
        interval(&native_string(&Some(v.contig.clone()))?, v.start, v.end)
    }
    impl Value {
        pub fn fromNative(value: &BreakpointComplications) -> Self {
            let duplication = if has_dup(value.kind) {
                value.duplication.as_ref().map(|d| Duplication {
                    span: Interval::from_native(&d.repeatUnitRefSpan),
                    referenceCopies: d.repeatNumOnRef,
                    contigCopies: d.repeatNumOnCtg,
                    referenceStrands: d.strandOnRef.clone(),
                    contigStrands: d.strandOnCtg.clone(),
                    cigars: d
                        .cigarStringsForDupSeqOnCtg
                        .iter()
                        .map(|s| Some(s.encode_utf16().collect()))
                        .collect(),
                    imprecise: d
                        .impreciseAffectedRefRange
                        .as_ref()
                        .map(Interval::from_native),
                    optimized: d.annotationFromOptimization,
                    transInsertion: d
                        .invertedTransInsertionRefSpan
                        .as_ref()
                        .map(Interval::from_native),
                })
            } else {
                None
            };
            Self {
                kind: value.kind,
                homology: Some(value.homologyForwardStrandRep.encode_utf16().collect()),
                inserted: Some(
                    value
                        .insertedSequenceForwardStrandRep
                        .encode_utf16()
                        .collect(),
                ),
                duplication,
            }
        }
        pub fn tryIntoNative(&self) -> HtsResult<BreakpointComplications> {
            let mut result = BreakpointComplications::fromSequences(
                self.kind,
                native_string(&self.homology)?,
                native_string(&self.inserted)?,
            );
            if let Some(d) = &self.duplication {
                result.duplication = Some(DuplicationAnnotation {
                    repeatUnitRefSpan: native_interval(&d.span)?,
                    repeatNumOnRef: d.referenceCopies,
                    repeatNumOnCtg: d.contigCopies,
                    strandOnRef: d.referenceStrands.clone(),
                    strandOnCtg: d.contigStrands.clone(),
                    cigarStringsForDupSeqOnCtg: d
                        .cigars
                        .iter()
                        .map(native_string)
                        .collect::<HtsResult<Vec<_>>>()?,
                    impreciseAffectedRefRange: d
                        .imprecise
                        .as_ref()
                        .map(native_interval)
                        .transpose()?,
                    annotationFromOptimization: d.optimized,
                    invertedTransInsertionRefSpan: d
                        .transInsertion
                        .as_ref()
                        .map(native_interval)
                        .transpose()?,
                });
            }
            Ok(result)
        }
        pub fn hashCode(&self) -> HtsResult<i32> {
            let hom = self
                .homology
                .as_ref()
                .ok_or_else(|| null_string("hashCode()", "homologyForwardStrandRep"))?;
            let ins = self
                .inserted
                .as_ref()
                .ok_or_else(|| null_string("hashCode()", "insertedSequenceForwardStrandRep"))?;
            let mut h = mix(units_hash(hom), units_hash(ins));
            if !has_dup(self.kind) {
                return Ok(h);
            }
            let d = self.duplication.as_ref().ok_or_else(missingDuplication)?;
            h = mix(
                mix(mix(h, d.span.hashCode()), d.referenceCopies),
                d.contigCopies,
            );
            for s in d.referenceStrands.iter().chain(&d.contigStrands) {
                h = mix(h, *s as i32);
            }
            use ComplicationKind::*;
            if matches!(
                self.kind,
                SmallDuplicationWithPreciseDupRange | InvertedDuplication
            ) {
                h = mix(
                    h,
                    d.cigars
                        .iter()
                        .fold(1, |h, s| mix(h, s.as_ref().map_or(0, |s| units_hash(s)))),
                );
            }
            if self.kind == SmallDuplicationWithImpreciseDupRange {
                h = mix(
                    h,
                    d.imprecise
                        .as_ref()
                        .ok_or_else(missingDuplication)?
                        .hashCode(),
                );
            }
            if self.kind == InvertedDuplication {
                h = mix(
                    mix(h, i32::from(d.optimized)),
                    d.transInsertion.as_ref().map_or(0, Interval::hashCode),
                );
            }
            Ok(h)
        }
        pub fn equals(&self, other: Option<&Self>) -> HtsResult<bool> {
            let Some(other) = other else {
                return Ok(false);
            };
            if std::ptr::eq(self, other) {
                return Ok(true);
            }
            if self.kind != other.kind {
                return Ok(false);
            }
            let h = self
                .homology
                .as_ref()
                .ok_or_else(|| null_string("equals(Object)", "homologyForwardStrandRep"))?;
            if other.homology.as_ref() != Some(h) {
                return Ok(false);
            }
            let i = self
                .inserted
                .as_ref()
                .ok_or_else(|| null_string("equals(Object)", "insertedSequenceForwardStrandRep"))?;
            if other.inserted.as_ref() != Some(i) {
                return Ok(false);
            }
            if !has_dup(self.kind) {
                return Ok(true);
            }
            let a = self.duplication.as_ref().ok_or_else(missingDuplication)?;
            let b = other.duplication.as_ref().ok_or_else(missingDuplication)?;
            if a.span != b.span
                || a.referenceCopies != b.referenceCopies
                || a.contigCopies != b.contigCopies
                || a.referenceStrands != b.referenceStrands
                || a.contigStrands != b.contigStrands
            {
                return Ok(false);
            }
            Ok(match self.kind {
                ComplicationKind::SmallDuplicationWithPreciseDupRange => a.cigars == b.cigars,
                ComplicationKind::SmallDuplicationWithImpreciseDupRange => {
                    a.imprecise == b.imprecise
                }
                ComplicationKind::InvertedDuplication => {
                    a.cigars == b.cigars
                        && a.optimized == b.optimized
                        && a.transInsertion == b.transInsertion
                }
                _ => true,
            })
        }
        pub fn serialize(&self, writer: &mut impl Write) -> HtsResult<()> {
            let mut out = KryoOutput::new(writer);
            let io = |e: io::Error| Failure(3, e.to_string());
            write_string(&mut out, &self.homology).map_err(io)?;
            write_string(&mut out, &self.inserted).map_err(io)?;
            if has_dup(self.kind) {
                let d = self.duplication.as_ref().ok_or_else(missingDuplication)?;
                write_interval(&mut out, &d.span).map_err(io)?;
                out.writeInt(d.referenceCopies).map_err(io)?;
                out.writeInt(d.contigCopies).map_err(io)?;
                for s in d.referenceStrands.iter().chain(&d.contigStrands) {
                    out.writeInt(*s as i32).map_err(io)?;
                }
                use ComplicationKind::*;
                if matches!(
                    self.kind,
                    SmallDuplicationWithPreciseDupRange | InvertedDuplication
                ) {
                    out.writeInt(
                        crate::sv_aligned_assembly::javaLength(d.cigars.len()).map_err(io)?,
                    )
                    .map_err(io)?;
                    for c in &d.cigars {
                        write_string(&mut out, c).map_err(io)?;
                    }
                }
                if self.kind == SmallDuplicationWithImpreciseDupRange {
                    write_interval(
                        &mut out,
                        d.imprecise.as_ref().ok_or_else(missingDuplication)?,
                    )
                    .map_err(io)?;
                }
                if self.kind == InvertedDuplication {
                    out.writeBytes(&[u8::from(d.optimized), u8::from(d.transInsertion.is_some())])
                        .map_err(io)?;
                    if let Some(v) = &d.transInsertion {
                        write_interval(&mut out, v).map_err(io)?;
                    }
                }
            }
            out.flush().map_err(io)
        }
        pub fn deserialize(kind: ComplicationKind, input: &mut impl Read) -> HtsResult<Self> {
            use crate::sv_aligned_assembly::{fixed, readCount, readInt};
            let mut value = Self {
                kind,
                homology: read_string(input)?,
                inserted: read_string(input)?,
                duplication: None,
            };
            if has_dup(kind) {
                let span = read_interval(input)?;
                let referenceCopies = readInt(input)?;
                let contigCopies = readInt(input)?;
                let referenceStrands = super::readStrands(input, referenceCopies)?;
                let contigStrands = super::readStrands(input, contigCopies)?;
                let mut cigars = Vec::new();
                use ComplicationKind::*;
                if matches!(
                    kind,
                    SmallDuplicationWithPreciseDupRange | InvertedDuplication
                ) {
                    for _ in 0..readCount(input)? {
                        cigars.push(read_string(input)?);
                    }
                }
                let imprecise = if kind == SmallDuplicationWithImpreciseDupRange {
                    Some(read_interval(input)?)
                } else {
                    None
                };
                let mut optimized = false;
                let mut transInsertion = None;
                if kind == InvertedDuplication {
                    optimized = fixed::<1>(input)?[0] == 1;
                    if fixed::<1>(input)?[0] == 1 {
                        transInsertion = Some(read_interval(input)?);
                    }
                }
                value.duplication = Some(Duplication {
                    span,
                    referenceCopies,
                    contigCopies,
                    referenceStrands,
                    contigStrands,
                    cigars,
                    imprecise,
                    optimized,
                    transInsertion,
                });
            }
            Ok(value)
        }
    }
    fn write_interval<W: Write>(out: &mut KryoOutput<W>, span: &Interval) -> io::Result<()> {
        write_string(out, &Some(span.contig.clone()))?;
        out.writeInt(span.start)?;
        out.writeInt(span.end)
    }
    fn read_interval(input: &mut impl Read) -> HtsResult<Interval> {
        let contig = read_string(input)?;
        let start = crate::sv_aligned_assembly::readInt(input)?;
        let end = crate::sv_aligned_assembly::readInt(input)?;
        if contig.is_none() || start <= 0 || end < start {
            return Err(Failure(3, format!(
            "java.lang.IllegalArgumentException: Invalid interval. Contig:{} start:{start} end:{end}", contig.as_ref().map_or_else(|| "null".to_owned(), |s| text(s)))));
        }
        Ok(Interval {
            contig: contig.unwrap(),
            start,
            end,
        })
    }
    fn write_string<W: Write>(out: &mut KryoOutput<W>, value: &JavaString) -> io::Result<()> {
        let Some(units) = value else {
            return out.writeBytes(&[0x80]);
        };
        if (2..64).contains(&units.len()) && units.iter().all(|c| *c < 128) {
            for (n, c) in units.iter().enumerate() {
                out.writeBytes(&[(*c as u8) | if n + 1 == units.len() { 128 } else { 0 }])?;
            }
            return Ok(());
        }
        if units.len() >= i32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "String exceeds Java length limit",
            ));
        }
        let count = units.len() + 1;
        let mut rest = count >> 6;
        out.writeBytes(&[0x80 | (count as u8 & 63) | if rest > 0 { 64 } else { 0 }])?;
        while rest != 0 {
            let part = rest as u8 & 127;
            rest >>= 7;
            out.writeBytes(&[part | if rest > 0 { 128 } else { 0 }])?;
        }
        for c in units {
            if *c < 128 {
                out.writeBytes(&[*c as u8])?;
            } else if *c < 2048 {
                out.writeBytes(&[0xc0 | (c >> 6) as u8, 0x80 | (c & 63) as u8])?;
            } else {
                out.writeBytes(&[
                    0xe0 | (c >> 12) as u8,
                    0x80 | ((c >> 6) & 63) as u8,
                    0x80 | (c & 63) as u8,
                ])?;
            }
        }
        Ok(())
    }
    fn read_string(input: &mut impl Read) -> HtsResult<JavaString> {
        let byte = |input: &mut _| -> HtsResult<u8> {
            Ok(crate::sv_aligned_assembly::fixed::<1>(input)?[0])
        };
        let first = byte(input)?;
        if first & 128 == 0 {
            let mut units = vec![u16::from(first)];
            loop {
                let b = byte(input)?;
                units.push(u16::from(b & 127));
                if b & 128 != 0 {
                    break;
                }
            }
            return Ok(Some(units));
        }
        let invalid = || Failure(3, "Invalid Kryo UTF-16 string.".into());
        let mut count = u64::from(first & 63);
        if first & 64 != 0 {
            for shift in [6, 13, 20, 27] {
                let b = byte(input)?;
                count |= u64::from(b & 127) << shift;
                if b & 128 == 0 {
                    break;
                }
                if shift == 27 {
                    return Err(invalid());
                }
            }
        }
        if count == 0 {
            return Ok(None);
        }
        if count > i32::MAX as u64 {
            return Err(invalid());
        }
        let mut units = Vec::with_capacity((count as usize - 1).min(128));
        for _ in 1..count {
            let c = byte(input)?;
            let mut cont = || -> HtsResult<u16> {
                let b = byte(input)?;
                if b & 0xc0 != 0x80 {
                    return Err(invalid());
                }
                Ok(u16::from(b & 63))
            };
            units.push(match c {
                0..=0x7f => u16::from(c),
                0xc0..=0xdf => u16::from(c & 31) << 6 | cont()?,
                0xe0..=0xef => u16::from(c & 15) << 12 | cont()? << 6 | cont()?,
                _ => return Err(invalid()),
            });
        }
        Ok(Some(units))
    }
}

#[cfg(test)]
mod wire_value_tests {
    use super::{
        wire::{Input, Value},
        BreakpointComplications, ComplicationKind,
    };
    use std::io::Cursor;
    #[test]
    fn lossless_null_and_lone_utf16_payloads_keep_original_hash_contracts() {
        let bytes = [0x82, 0xed, 0xa0, 0x80, 0x81];
        let value = Value::deserialize(
            ComplicationKind::SimpleInsDelOrReplacement,
            &mut Cursor::new(bytes),
        )
        .unwrap();
        assert_eq!(value.homology, Some(vec![0xd800]));
        assert_eq!(value.hashCode().unwrap(), 1_714_176);
        let mut out = Vec::new();
        value.serialize(&mut out).unwrap();
        assert_eq!(out, bytes);
        assert!(value.equals(Some(&value.clone())).unwrap());
        assert!(value.tryIntoNative().is_err());
        let value = Value::deserialize(
            ComplicationKind::SimpleInsDelOrReplacement,
            &mut Cursor::new([0x80, 0x81]),
        )
        .unwrap();
        let mut out = Vec::new();
        value.serialize(&mut out).unwrap();
        assert_eq!(out, [0x80, 0x81]);
        assert_eq!(value.hashCode().unwrap_err().1, "java.lang.NullPointerException: Cannot invoke \"String.hashCode()\" because \"this.homologyForwardStrandRep\" is null");
        assert!(value.equals(Some(&value)).unwrap());
        assert!(!value.equals(None).unwrap());
        assert!(value.equals(Some(&value.clone())).is_err());
    }
    #[test]
    fn explicit_input_capacity_matches_original_primitive_preconditions() {
        for capacity in [0, 1, 2, 3, 4, 16] {
            let mut input = Input::new(Cursor::new(Vec::<u8>::new()), capacity);
            let message = crate::sv_aligned_assembly::readInt(&mut input)
                .unwrap_err()
                .1;
            let expected = if capacity < 4 {
                format!("com.esotericsoftware.kryo.KryoException: Buffer too small: capacity: {capacity}, required: 4")
            } else {
                "com.esotericsoftware.kryo.KryoException: Buffer underflow.".into()
            };
            assert_eq!(message, expected);
        }
        let mut input = Input::new(Cursor::new(Vec::<u8>::new()), 0);
        let error = Value::deserialize(ComplicationKind::InterChromosome, &mut input).unwrap_err();
        assert_eq!(
            error.1,
            "com.esotericsoftware.kryo.KryoException: Buffer too small: capacity: 0, required: 1"
        );
    }
    #[test]
    fn native_and_lossless_wire_values_preserve_standard_unicode() {
        for size in [0, 1, 2, 63, 64, 4095, 4096, 8192] {
            let b = BreakpointComplications::fromSequences(
                ComplicationKind::SimpleInsDelOrReplacement,
                "Å🧬\0".repeat(size),
                "AC".repeat(size),
            );
            let w = Value::fromNative(&b);
            assert_eq!(w.hashCode().unwrap(), b.hashCode().unwrap());
            let mut a = Vec::new();
            let mut c = Vec::new();
            b.serialize(&mut a).unwrap();
            w.serialize(&mut c).unwrap();
            assert_eq!(a, c);
            let v = Value::deserialize(w.kind, &mut Cursor::new(&c)).unwrap();
            assert!(w.equals(Some(&v)).unwrap());
            assert_eq!(v.tryIntoNative().unwrap(), b);
        }
    }
}
