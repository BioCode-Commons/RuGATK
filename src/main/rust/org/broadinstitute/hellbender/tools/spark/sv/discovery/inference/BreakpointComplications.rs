//! Homology, inserted bases and duplication spans of simple adjacencies.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{
        HOMOLOGY, HOMOLOGY_LENGTH, INSERTED_SEQUENCE, INSERTED_SEQUENCE_LENGTH,
    },
    simple_interval::SimpleInterval,
    sv_alignment_interval::AlignmentInterval,
    sv_simple_chimera::{DistancesBetweenAlignmentsOnRefAndOnRead, SimpleChimera},
    sv_strand::Strand,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarElement};
use ruhtsjdk::htsjdk::{samtools::util::SequenceUtil, variant::variantcontext::VariantAttribute};
use rupicard_jdk::java::lang::j_str::JStr;
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ComplicationType {
    IntraChrStrandSwitch,
    IntraChrRefOrderSwap,
    InterChromosome,
    SimpleInsDelOrReplacement,
    SmallDuplication,
}

#[derive(Debug, Eq, PartialEq)]
pub struct InvertedDuplicationBreakpointComplications {
    dupSeqRepeatUnitRefSpan: SimpleInterval,
    dupSeqStrandOnCtg: [Strand; 2],
    invertedTransInsertionRefSpan: Option<SimpleInterval>,
}

impl InvertedDuplicationBreakpointComplications {
    pub fn getDupSeqRepeatUnitRefSpan(&self) -> &SimpleInterval {
        &self.dupSeqRepeatUnitRefSpan
    }
    pub fn getDupSeqOrientationsOnCtg(&self) -> &[Strand] {
        &self.dupSeqStrandOnCtg
    }
    pub fn getInvertedTransInsertionRefSpan(&self) -> Option<&SimpleInterval> {
        self.invertedTransInsertionRefSpan.as_ref()
    }
    fn resolveComplicationForInvDup(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
    ) -> HtsResult<Self> {
        use Strand::{NEGATIVE, POSITIVE};
        let a = &first.referenceSpan;
        let b = &second.referenceSpan;
        let interval = |start, end| {
            SimpleInterval::new(Some(a.getContig()), start, end)
                .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
        };
        let repeat = interval(a.getStart().max(b.getStart()), a.getEnd().min(b.getEnd()))?;
        let (start, landing, has_insert, strands) = if first.forwardStrand {
            let (u, v) = (a.getEnd(), b.getEnd());
            let insert = if a.getStart() <= b.getStart() {
                u < v
            } else {
                v < u
            };
            (u, v, insert, [POSITIVE, NEGATIVE])
        } else {
            let (u, v) = (a.getStart(), b.getStart());
            let insert = if a.getEnd() >= b.getEnd() {
                v < u
            } else {
                u < v
            };
            (u, v, insert, [NEGATIVE, POSITIVE])
        };
        Ok(Self {
            dupSeqRepeatUnitRefSpan: repeat,
            dupSeqStrandOnCtg: strands,
            invertedTransInsertionRefSpan: if has_insert {
                Some(interval(
                    start.min(landing).wrapping_add(1),
                    start.max(landing),
                )?)
            } else {
                None
            },
        })
    }
    fn hashCode(&self, parent: i32) -> i32 {
        // The empty Java CIGAR list hashes to 1. The optimization flag is false.
        [
            self.dupSeqRepeatUnitRefSpan.hashCode(),
            1,
            2,
            Strand::POSITIVE as i32,
            self.dupSeqStrandOnCtg[0] as i32,
            self.dupSeqStrandOnCtg[1] as i32,
            1,
            0,
            self.invertedTransInsertionRefSpan
                .as_ref()
                .map_or(0, SimpleInterval::hashCode),
        ]
        .into_iter()
        .fold(parent, |h, v| h.wrapping_mul(31).wrapping_add(v))
    }
}

#[derive(Default)]
struct TandemRepeatStructure {
    lowerRepeatNumberEstimate: i32,
    higherRepeatNumberEstimate: i32,
    repeatedSeqLen: i32,
    pseudoHomologyLen: i32,
}

impl TandemRepeatStructure {
    const MAX_LOWER_CN: i32 = 10;
    fn new(ref_gap: i32, ctg_gap: i32) -> Self {
        let lower = ref_gap.min(ctg_gap).wrapping_abs();
        let higher = ref_gap.max(ctg_gap).wrapping_abs();
        let mut best = Self::default();
        let mut err = i64::MAX;
        // The order and strict comparison preserve the first optimum on ties.
        for cn2 in 1..Self::MAX_LOWER_CN {
            for cn1 in cn2 + 1..=2 * cn2 {
                let bound = if cn1 == 2 * cn2 { lower } else { higher };
                for l in 2..=bound {
                    for lambda in 0..l {
                        let d1 = (2 * cn2 - cn1).wrapping_mul(l).wrapping_add(lambda);
                        let d2 = cn2.wrapping_mul(l).wrapping_add(lambda);
                        let newErr = higher
                            .wrapping_sub(d1)
                            .wrapping_abs()
                            .wrapping_add(lower.wrapping_sub(d2).wrapping_abs())
                            as i64;
                        if newErr < err {
                            err = newErr;
                            best = Self {
                                lowerRepeatNumberEstimate: cn2,
                                higherRepeatNumberEstimate: cn1,
                                repeatedSeqLen: l,
                                pseudoHomologyLen: lambda,
                            };
                            if err < 1 {
                                return best;
                            }
                        }
                    }
                }
            }
        }
        best
    }
}

#[derive(Debug, Eq, PartialEq)]
enum DupRange {
    Precise(Vec<String>),
    Imprecise(SimpleInterval),
}

#[derive(Debug, Eq, PartialEq)]
pub struct SmallDuplicationBreakpointComplications {
    dupSeqRepeatUnitRefSpan: SimpleInterval,
    dupSeqRepeatNumOnRef: i32,
    dupSeqRepeatNumOnCtg: i32,
    range: DupRange,
}

impl SmallDuplicationBreakpointComplications {
    pub fn getDupSeqRepeatUnitRefSpan(&self) -> &SimpleInterval {
        &self.dupSeqRepeatUnitRefSpan
    }
    pub fn getDupSeqRepeatNumOnRef(&self) -> i32 {
        self.dupSeqRepeatNumOnRef
    }
    pub fn getDupSeqRepeatNumOnCtg(&self) -> i32 {
        self.dupSeqRepeatNumOnCtg
    }
    pub fn getDupSeqOrientationsOnCtg(&self) -> &[Strand] {
        // All small duplications are positive. The higher estimate is at most 18.
        const POSITIVE: [Strand; 18] = [Strand::POSITIVE; 18];
        &POSITIVE[..self.dupSeqRepeatNumOnCtg as usize]
    }
    pub fn getCigarStringsForDupSeqOnCtgForwardStrandRep(&self) -> Option<&[String]> {
        match &self.range {
            DupRange::Precise(c) => Some(c),
            _ => None,
        }
    }
    pub fn getImpreciseDupAffectedRefRange(&self) -> Option<&SimpleInterval> {
        match &self.range {
            DupRange::Imprecise(r) => Some(r),
            _ => None,
        }
    }
    pub fn isDupContraction(&self) -> bool {
        self.dupSeqRepeatNumOnRef > self.dupSeqRepeatNumOnCtg
    }
    pub(crate) fn expansionLength(&self) -> i32 {
        (self.dupSeqRepeatNumOnCtg - self.dupSeqRepeatNumOnRef)
            .wrapping_mul(self.dupSeqRepeatUnitRefSpan.size())
    }
    fn hashCode(&self, parent: i32) -> i32 {
        let mut hash = parent;
        for field in [
            self.dupSeqRepeatUnitRefSpan.hashCode(),
            self.dupSeqRepeatNumOnRef,
            self.dupSeqRepeatNumOnCtg,
        ] {
            hash = hash.wrapping_mul(31).wrapping_add(field);
        }
        for _ in 0..self.dupSeqRepeatNumOnRef + self.dupSeqRepeatNumOnCtg {
            hash = hash.wrapping_mul(31).wrapping_add(Strand::POSITIVE as i32);
        }
        let tail = match &self.range {
            DupRange::Precise(cigars) => cigars.iter().fold(1i32, |h, s| {
                h.wrapping_mul(31)
                    .wrapping_add(JStr::from(s.as_str()).hashCode())
            }),
            DupRange::Imprecise(span) => span.hashCode(),
        };
        hash.wrapping_mul(31).wrapping_add(tail)
    }
    fn toVariantAttributes(&self, attrs: &mut Vec<(&'static str, VariantAttribute)>) {
        use crate::gatksv_vcf_constants as c;
        attrs.push((
            c::DUP_REPEAT_UNIT_REF_SPAN,
            self.dupSeqRepeatUnitRefSpan.to_string().into(),
        ));
        attrs.push((
            c::DUPLICATION_NUMBERS,
            format!(
                "{},{}",
                self.dupSeqRepeatNumOnRef, self.dupSeqRepeatNumOnCtg
            )
            .into(),
        ));
        attrs.push((
            c::DUP_ORIENTATIONS,
            "+".repeat(self.dupSeqRepeatNumOnCtg as usize).into(),
        ));
        let flag = if self.dupSeqRepeatNumOnRef < self.dupSeqRepeatNumOnCtg {
            c::DUP_TAN_EXPANSION_STRING
        } else {
            c::DUP_TAN_CONTRACTION_STRING
        };
        attrs.push((flag, String::new().into()));
        match &self.range {
            DupRange::Precise(cigars) => {
                if !cigars.is_empty() {
                    attrs.push((c::DUP_SEQ_CIGARS, cigars.join(",").into()));
                }
            }
            DupRange::Imprecise(span) => {
                attrs.push((c::DUP_ANNOTATIONS_IMPRECISE, String::new().into()));
                attrs.push((c::DUP_IMPRECISE_AFFECTED_RANGE, span.to_string().into()));
            }
        }
    }

    fn extractCigarForTandupExpansion(
        region: &AlignmentInterval,
        end: i32,
        start: i32,
    ) -> HtsResult<Cigar> {
        let forward = region.forwardStrand;
        let elements = region.cigarAlong5to3DirectionOfContig.getCigarElements();
        let mut result = Vec::with_capacity(elements.len());
        let mut pos = if forward {
            region.referenceSpan.getStart()
        } else {
            region.referenceSpan.getEnd()
        };
        for item in elements {
            let op = item.getOperator();
            if op.isClipping() {
                continue;
            }
            let len = item.getLength();
            if op.consumesReferenceBases() {
                pos = if forward {
                    pos.wrapping_add(len)
                } else {
                    pos.wrapping_sub(len)
                };
            }
            let offset = if forward {
                pos.wrapping_sub(start)
            } else {
                end.wrapping_sub(pos)
            };
            if offset <= 0 {
                continue;
            }
            let overshoot = (if forward {
                pos.wrapping_sub(end)
            } else {
                start.wrapping_sub(pos)
            })
            .wrapping_sub(1);
            let retained = if overshoot > 0 {
                len.wrapping_sub(overshoot)
            } else if result.is_empty() {
                offset
            } else {
                len
            };
            result.push(
                CigarElement::new(retained, op)
                    .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?,
            );
            if overshoot > 0 {
                break;
            }
        }
        if !forward {
            result.reverse();
        }
        Ok(Cigar::fromCigarElements(result))
    }

    fn interval(chrom: &str, start: i32, end: i32) -> HtsResult<SimpleInterval> {
        SimpleInterval::new(Some(chrom), start, end)
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
    }

    fn resolveComplicationForSimpleTandupExpansion(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        d: &DistancesBetweenAlignmentsOnRefAndOnRead,
    ) -> HtsResult<(Self, [i32; 2])> {
        let span = Self::interval(
            first.referenceSpan.getContig(),
            d.rightAlnRefStart,
            d.leftAlnRefEnd,
        )?;
        let a = Self::extractCigarForTandupExpansion(first, d.leftAlnRefEnd, d.rightAlnRefStart)?;
        let b = Self::extractCigarForTandupExpansion(second, d.leftAlnRefEnd, d.rightAlnRefStart)?;
        // Keep the decoded lengths in contig order for the haplotype slice. Only
        // the forward-strand CIGAR strings are written to the VCF in reference order.
        let lengths = [a.getReadLength(), b.getReadLength()];
        let mut cigars = vec![a.to_string(), b.to_string()];
        if !first.forwardStrand {
            cigars.swap(0, 1);
        }
        Ok((
            Self {
                dupSeqRepeatUnitRefSpan: span,
                dupSeqRepeatNumOnRef: 1,
                dupSeqRepeatNumOnCtg: 2,
                range: DupRange::Precise(cigars),
            },
            lengths,
        ))
    }

    fn resolveComplicationForSimpleTandupContraction(
        chrom: &str,
        d: &DistancesBetweenAlignmentsOnRefAndOnRead,
    ) -> HtsResult<Self> {
        let start = d
            .leftAlnRefEnd
            .wrapping_sub(d.firstAlnCtgEnd.wrapping_sub(d.secondAlnCtgStart));
        Ok(Self {
            dupSeqRepeatUnitRefSpan: Self::interval(chrom, start, d.leftAlnRefEnd)?,
            dupSeqRepeatNumOnRef: 2,
            dupSeqRepeatNumOnCtg: 1,
            range: DupRange::Precise(Vec::new()),
        })
    }

    fn computeAffectedRefRegion(
        chrom: &str,
        expansion: bool,
        d: &DistancesBetweenAlignmentsOnRefAndOnRead,
        unit: i32,
    ) -> HtsResult<SimpleInterval> {
        let margin = if expansion { 0 } else { unit };
        Self::interval(
            chrom,
            d.rightAlnRefStart.wrapping_sub(margin),
            d.leftAlnRefEnd.wrapping_add(margin),
        )
    }

    fn imprecise(chrom: &str, d: &DistancesBetweenAlignmentsOnRefAndOnRead) -> HtsResult<Self> {
        let expansion = d.gapBetweenAlignRegionsOnRef < d.gapBetweenAlignRegionsOnCtg;
        let repeat = TandemRepeatStructure::new(
            d.gapBetweenAlignRegionsOnRef,
            d.gapBetweenAlignRegionsOnCtg,
        );
        let low = repeat.lowerRepeatNumberEstimate;
        let high = repeat.higherRepeatNumberEstimate;
        let unit = repeat.repeatedSeqLen;
        let start = d
            .leftAlnRefEnd
            .wrapping_sub(repeat.pseudoHomologyLen)
            .wrapping_sub(unit.wrapping_mul(low))
            .wrapping_add(1);
        Ok(Self {
            dupSeqRepeatUnitRefSpan: Self::interval(
                chrom,
                start,
                start.wrapping_add(unit).wrapping_sub(1),
            )?,
            dupSeqRepeatNumOnRef: if expansion { low } else { high },
            dupSeqRepeatNumOnCtg: if expansion { high } else { low },
            range: DupRange::Imprecise(Self::computeAffectedRefRegion(chrom, expansion, d, unit)?),
        })
    }
}

impl fmt::Display for SmallDuplicationBreakpointComplications {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let strands = |n: i32| vec!["+"; n as usize].join(", ");
        write!(f, "\ttandem duplication repeat unit ref span: {}\tref repeat num: {}\tctg repeat num: {}\tdupSeqStrandOnRef: [{}]\tdupSeqStrandOnCtg: [{}]\t",
            self.dupSeqRepeatUnitRefSpan, self.dupSeqRepeatNumOnRef, self.dupSeqRepeatNumOnCtg,
            strands(self.dupSeqRepeatNumOnRef), strands(self.dupSeqRepeatNumOnCtg))?;
        match &self.range {
            DupRange::Precise(cigars) => {
                f.write_str("\tprecise cigarStringsForDupSeqOnCtg:\t")?;
                if !cigars.is_empty() {
                    write!(f, "[{}]", cigars.join(", "))?;
                }
                Ok(())
            }
            DupRange::Imprecise(_) => f.write_str("\timprecise:"),
        }
    }
}

#[derive(Debug, Eq, PartialEq)]
pub struct BreakpointComplications {
    kind: ComplicationType,
    homologyForwardStrandRep: String,
    insertedSequenceForwardStrandRep: String,
    inverted: Option<Box<InvertedDuplicationBreakpointComplications>>,
    tandem: Option<Box<SmallDuplicationBreakpointComplications>>,
}

impl BreakpointComplications {
    pub fn new(
        kind: ComplicationType,
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        contigSequence: &[u8],
        firstAfterSecond: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            kind,
            inverted: None,
            tandem: None,
            homologyForwardStrandRep: Self::inferHomology(
                first,
                second,
                contigSequence,
                firstAfterSecond,
            )?,
            insertedSequenceForwardStrandRep: Self::inferInsertedSequence(
                first,
                second,
                contigSequence,
                firstAfterSecond,
            )?,
        })
    }

    pub(crate) fn smallDuplication(
        ca: &SimpleChimera,
        seq: &[u8],
        after: bool,
        d: &DistancesBetweenAlignmentsOnRefAndOnRead,
    ) -> HtsResult<(Self, Option<[i32; 2]>)> {
        use SmallDuplicationBreakpointComplications as Dup;
        let first = &ca.regionWithLowerCoordOnContig;
        let second = &ca.regionWithHigherCoordOnContig;
        let chrom = first.referenceSpan.getContig();
        let mut homology = String::new();
        let mut inserted = String::new();
        let (details, lengths) =
            if d.gapBetweenAlignRegionsOnRef < 0 && d.gapBetweenAlignRegionsOnCtg >= 0 {
                if d.gapBetweenAlignRegionsOnCtg != 0 {
                    inserted = Self::inferInsertedSequence(first, second, seq, after)?;
                }
                let (details, lengths) =
                    Dup::resolveComplicationForSimpleTandupExpansion(first, second, d)?;
                (details, Some(lengths))
            } else {
                homology = Self::inferHomology(first, second, seq, after)?;
                if d.gapBetweenAlignRegionsOnRef == 0 {
                    (
                        Dup::resolveComplicationForSimpleTandupContraction(chrom, d)?,
                        None,
                    )
                } else {
                    (Dup::imprecise(chrom, d)?, None)
                }
            };
        Ok((
            Self {
                kind: ComplicationType::SmallDuplication,
                homologyForwardStrandRep: homology,
                insertedSequenceForwardStrandRep: inserted,
                inverted: None,
                tandem: Some(Box::new(details)),
            },
            lengths,
        ))
    }
    pub fn smallDuplicationDetails(&self) -> Option<&SmallDuplicationBreakpointComplications> {
        self.tandem.as_deref()
    }
    pub(crate) fn invertedDuplication(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        seq: &[u8],
        firstAfterSecond: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            kind: ComplicationType::IntraChrStrandSwitch,
            tandem: None,
            homologyForwardStrandRep: String::new(),
            insertedSequenceForwardStrandRep: Self::inferInsertedSequence(
                first,
                second,
                seq,
                firstAfterSecond,
            )?,
            inverted: Some(Box::new(
                InvertedDuplicationBreakpointComplications::resolveComplicationForInvDup(
                    first, second,
                )?,
            )),
        })
    }
    pub fn invertedDuplicationDetails(
        &self,
    ) -> Option<&InvertedDuplicationBreakpointComplications> {
        self.inverted.as_deref()
    }
    pub fn getHomologyForwardStrandRep(&self) -> &str {
        &self.homologyForwardStrandRep
    }
    pub fn getInsertedSequenceForwardStrandRep(&self) -> &str {
        &self.insertedSequenceForwardStrandRep
    }
    pub(crate) fn altHaplotypeSequence(&self) -> &[u8] {
        match self.kind {
            ComplicationType::SimpleInsDelOrReplacement => {
                self.insertedSequenceForwardStrandRep.as_bytes()
            }
            _ => &[],
        }
    }
    pub fn hasDuplicationAnnotation(&self) -> bool {
        // GATK 4.7's inverted duplication is a BND subclass and inherits false.
        self.tandem.is_some()
    }

    pub fn hashCode(&self) -> i32 {
        let parent = JStr::from(self.getHomologyForwardStrandRep())
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(JStr::from(self.getInsertedSequenceForwardStrandRep()).hashCode());
        if let Some(d) = &self.tandem {
            return d.hashCode(parent);
        }
        self.inverted
            .as_ref()
            .map_or(parent, |d| d.hashCode(parent))
    }

    pub fn toVariantAttributes(&self) -> Vec<(&'static str, VariantAttribute)> {
        let mut attrs = Vec::new();
        for (key, lenKey, sequence) in [
            (
                INSERTED_SEQUENCE,
                INSERTED_SEQUENCE_LENGTH,
                self.getInsertedSequenceForwardStrandRep(),
            ),
            (
                HOMOLOGY,
                HOMOLOGY_LENGTH,
                self.getHomologyForwardStrandRep(),
            ),
        ] {
            if !sequence.is_empty() {
                attrs.push((key, sequence.to_owned().into()));
                attrs.push((lenKey, (sequence.encode_utf16().count() as i32).into()));
            }
        }
        if let Some(d) = &self.tandem {
            d.toVariantAttributes(&mut attrs);
        }
        attrs
    }

    pub fn inferHomology(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        seq: &[u8],
        firstAfterSecond: bool,
    ) -> HtsResult<String> {
        if first.endInAssembledContig < second.startInAssembledContig {
            return Ok(String::new());
        }
        Self::reverseComplementIfNecessary(
            seq,
            second.startInAssembledContig.wrapping_sub(1),
            first.endInAssembledContig,
            first,
            second,
            firstAfterSecond,
        )
    }

    pub fn inferInsertedSequence(
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        seq: &[u8],
        firstAfterSecond: bool,
    ) -> HtsResult<String> {
        let end = second.startInAssembledContig.wrapping_sub(1);
        if first.endInAssembledContig >= end {
            return Ok(String::new());
        }
        Self::reverseComplementIfNecessary(
            seq,
            first.endInAssembledContig,
            end,
            first,
            second,
            firstAfterSecond,
        )
    }

    fn reverseComplementIfNecessary(
        sequence: &[u8],
        start: i32,
        end: i32,
        first: &AlignmentInterval,
        second: &AlignmentInterval,
        firstAfterSecond: bool,
    ) -> HtsResult<String> {
        let reverse = if first.forwardStrand == second.forwardStrand {
            !first.forwardStrand
        } else {
            firstAfterSecond == first.forwardStrand
        };
        let data = Self::copyOfRange(sequence, start, end, reverse)?;
        Ok(String::from_utf8(data)
            .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()))
    }

    pub(crate) fn copyOfRange(
        sequence: &[u8],
        start: i32,
        end: i32,
        reverse: bool,
    ) -> HtsResult<Vec<u8>> {
        if start > end {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {start} > {end}"),
            ));
        }
        if start < 0 || start as usize > sequence.len() {
            return Err(Failure(
                3,
                format!("java.lang.ArrayIndexOutOfBoundsException: {start}"),
            ));
        }
        // Arrays.copyOfRange pads a range extending past the input with zeroes.
        let mut data = sequence[start as usize..sequence.len().min(end as usize)].to_vec();
        data.resize((end - start) as usize, 0);
        if reverse {
            SequenceUtil::reverseComplementInPlace(&mut data);
        }
        Ok(data)
    }
}

impl fmt::Display for BreakpointComplications {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "homology: {}\tinserted sequence: {}",
            self.homologyForwardStrandRep, self.insertedSequenceForwardStrandRep
        )?;
        if let Some(d) = &self.tandem {
            write!(f, "{d}")?;
        }
        if let Some(d) = &self.inverted {
            write!(f, "\ttandem duplication repeat unit ref span: {}\tref repeat num: 1\tctg repeat num: 2\tdupSeqStrandOnRef: [+]\tdupSeqStrandOnCtg: [{}, {}]\tcigarStringsForDupSeqOnCtg: []\ttandupAnnotationIsFromSimpleOptimization: false\tinvertedTransInsertionRefSpan: ",
                d.dupSeqRepeatUnitRefSpan, d.dupSeqStrandOnCtg[0], d.dupSeqStrandOnCtg[1])?;
            if let Some(span) = &d.invertedTransInsertionRefSpan {
                write!(f, "{span}")?;
            }
        }
        Ok(())
    }
}
