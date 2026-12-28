//! Novel adjacencies and the ordered VCF records they produce.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    simple_sv_type::SimpleSVType,
    structural_variation_discovery_arguments::STRUCTURAL_VARIANT_SIZE_LOWER_BOUND,
    sv_break_end_variant_type::BreakEndVariantType,
    sv_breakpoint_complications::BreakpointComplications,
    sv_breakpoints_inference::BreakpointsInference,
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_simple_chimera::SimpleChimera,
    sv_strand_switch::StrandSwitch,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::fmt;

pub enum ResolvedVariant {
    Simple(SimpleSVType),
    BreakEnd(BreakEndVariantType),
}

impl std::ops::Deref for ResolvedVariant {
    type Target = SvType;
    fn deref(&self) -> &SvType {
        match self {
            Self::Simple(s) => s,
            Self::BreakEnd(b) => b,
        }
    }
}

impl fmt::Display for ResolvedVariant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&**self, f)
    }
}

impl ResolvedVariant {
    pub fn hashCode(&self) -> i32 {
        match self {
            Self::Simple(s) => s.hashCode(),
            Self::BreakEnd(b) => b.hashCode(),
        }
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        match (self, other) {
            (Self::Simple(a), Some(Self::Simple(b))) => a.equals(Some(b)),
            (Self::BreakEnd(a), Some(Self::BreakEnd(b))) => a.equals(Some(b)),
            _ => false,
        }
    }
}

pub struct NovelAdjacencyAndAltHaplotype {
    leftJustifiedLeftRefLoc: SimpleInterval,
    leftJustifiedRightRefLoc: SimpleInterval,
    strandSwitch: StrandSwitch,
    complication: BreakpointComplications,
    altHaplotypeSequence: Option<Box<[u8]>>,
    inferredType: TypeInferredFromSimpleChimera,
}

impl NovelAdjacencyAndAltHaplotype {
    pub fn new(
        simpleChimera: &SimpleChimera,
        contigSequence: &[u8],
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let inference = BreakpointsInference::getInferenceClass(simpleChimera, contigSequence, dictionary)
            .map_err(|err| {
                if err.1.starts_with("java.lang.IllegalArgumentException:") {
                    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: Erred when inferring breakpoint location and event type from chimeric alignment:\n{simpleChimera}"))
                } else { err }
            })?;
        Ok(Self {
            leftJustifiedLeftRefLoc: inference.left,
            leftJustifiedRightRefLoc: inference.right,
            strandSwitch: simpleChimera.strandSwitch,
            complication: inference.complications,
            altHaplotypeSequence: inference.altHaplotypeSequence,
            inferredType: inference.event,
        })
    }

    pub fn getLeftJustifiedLeftRefLoc(&self) -> &SimpleInterval {
        &self.leftJustifiedLeftRefLoc
    }
    pub fn getLeftJustifiedRightRefLoc(&self) -> &SimpleInterval {
        &self.leftJustifiedRightRefLoc
    }
    pub fn getStrandSwitch(&self) -> StrandSwitch {
        self.strandSwitch
    }
    pub fn getComplication(&self) -> &BreakpointComplications {
        &self.complication
    }
    pub fn getTypeInferredFromSimpleChimera(&self) -> TypeInferredFromSimpleChimera {
        self.inferredType
    }
    pub fn getAltHaplotypeSequence(&self) -> &[u8] {
        self.altHaplotypeSequence
            .as_deref()
            .unwrap_or_else(|| self.complication.altHaplotypeSequence())
    }
    pub fn hasInsertedSequence(&self) -> bool {
        !self
            .complication
            .getInsertedSequenceForwardStrandRep()
            .is_empty()
    }
    pub fn hasDuplicationAnnotation(&self) -> bool {
        self.complication.hasDuplicationAnnotation()
    }
    pub fn getLengthForDupTandemExpansion(&self) -> HtsResult<i32> {
        let dup = self.complication.smallDuplicationDetails().ok_or_else(|| {
            Failure(
                3,
                "java.lang.ClassCastException: expected small duplication".into(),
            )
        })?;
        if dup.isDupContraction() {
            return Err(Failure(3, format!("java.lang.UnsupportedOperationException: Trying to extract length from a duplication contraction: {self}")));
        }
        let inserted = self
            .complication
            .getInsertedSequenceForwardStrandRep()
            .encode_utf16()
            .count() as i32;
        Ok(inserted.wrapping_add(dup.expansionLength()))
    }
    pub fn getDistanceBetweenNovelAdjacencies(&self) -> i32 {
        let a = self.getLeftJustifiedLeftRefLoc();
        let b = self.getLeftJustifiedRightRefLoc();
        if a.getContig() == b.getContig() {
            b.getEnd().wrapping_sub(a.getStart())
        } else {
            -1
        }
    }

    pub fn isCandidateForFatInsertion(&self) -> bool {
        self.inferredType == TypeInferredFromSimpleChimera::RPL
            && self.getDistanceBetweenNovelAdjacencies() < STRUCTURAL_VARIANT_SIZE_LOWER_BOUND
    }

    pub fn getIntervalForFatInsertion(&self) -> HtsResult<SimpleInterval> {
        if !self.isCandidateForFatInsertion() {
            return Err(Failure(3, format!("java.lang.UnsupportedOperationException: trying to get interval from a novel adjacency that is not a fat insertion: {self}")));
        }
        let left = self.getLeftJustifiedLeftRefLoc();
        SimpleInterval::new(
            Some(left.getContig()),
            left.getStart(),
            self.getLeftJustifiedRightRefLoc().getEnd(),
        )
        .map_err(|e| Failure(3, e.to_string()))
    }

    pub fn toSimpleOrBNDTypes(
        &self,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Vec<ResolvedVariant>> {
        use ResolvedVariant::Simple;
        use TypeInferredFromSimpleChimera::*;
        let deletion = || SimpleSVType::deletion(self, reference).map(Simple);
        let insertion = || SimpleSVType::insertion(self, reference).map(Simple);
        match self.inferredType {
            SIMPLE_DEL | DEL_DUP_CONTRACTION => Ok(vec![deletion()?]),
            SMALL_DUP_CPX | SMALL_DUP_EXPANSION => {
                let dup = self
                    .complication
                    .smallDuplicationDetails()
                    .expect("tandem repeat inference");
                let v = if dup.isDupContraction() {
                    deletion()?
                } else if dup.getDupSeqRepeatUnitRefSpan().size()
                    < STRUCTURAL_VARIANT_SIZE_LOWER_BOUND
                {
                    insertion()?
                } else {
                    Simple(SimpleSVType::duplicationTandem(self, reference)?)
                };
                Ok(vec![v])
            }
            SIMPLE_INS => Ok(vec![insertion()?]),
            RPL if self.isCandidateForFatInsertion() => Ok(vec![insertion()?]),
            RPL => {
                let del = deletion()?;
                if self
                    .getComplication()
                    .getInsertedSequenceForwardStrandRep()
                    .encode_utf16()
                    .take(STRUCTURAL_VARIANT_SIZE_LOWER_BOUND as usize)
                    .count()
                    < STRUCTURAL_VARIANT_SIZE_LOWER_BOUND as usize
                {
                    Ok(vec![del])
                } else {
                    Ok(vec![del, insertion()?])
                }
            }
            _ => Ok(BreakEndVariantType::getOrderedMates(self, reference)?
                .map(ResolvedVariant::BreakEnd)
                .into()),
        }
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other.is_some_and(|b| {
            self.leftJustifiedLeftRefLoc == b.leftJustifiedLeftRefLoc
                && self.leftJustifiedRightRefLoc == b.leftJustifiedRightRefLoc
                && self.strandSwitch == b.strandSwitch
                && self.complication == b.complication
                && self.getAltHaplotypeSequence() == b.getAltHaplotypeSequence()
        })
    }

    pub fn hashCode(&self) -> i32 {
        let bases = self.getAltHaplotypeSequence().iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        });
        [
            self.leftJustifiedRightRefLoc.hashCode(),
            self.strandSwitch as i32,
            self.complication.hashCode(),
            bases,
        ]
        .into_iter()
        .fold(self.leftJustifiedLeftRefLoc.hashCode(), |h, v| {
            h.wrapping_mul(31).wrapping_add(v)
        })
    }
}

impl fmt::Display for NovelAdjacencyAndAltHaplotype {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}\t{}\t{:?}\t{}",
            self.leftJustifiedLeftRefLoc,
            self.leftJustifiedRightRefLoc,
            self.strandSwitch,
            self.complication
        )
    }
}
