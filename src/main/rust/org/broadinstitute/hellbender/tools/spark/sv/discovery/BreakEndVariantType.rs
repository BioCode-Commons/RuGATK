//! Paired VCF breakends in upstream, downstream order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{BREAKEND_STR, INTERVAL_VARIANT_ID_FIELD_SEPARATOR, INV33, INV55},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    sv_inferred_type::TypeInferredFromSimpleChimera,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype,
    sv_strand_switch::StrandSwitch,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::{samtools::util::SequenceUtil, variant::variantcontext::Allele};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{borrow::Cow, fmt, ops::Deref};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    IntraChromosomalStrandSwitch55BreakEnd,
    IntraChromosomalStrandSwitch33BreakEnd,
    IntraChromosomeRefOrderSwap,
    InterChromosomeBreakend,
}

impl Kind {
    fn attribute(self) -> Option<&'static str> {
        match self {
            Self::IntraChromosomalStrandSwitch55BreakEnd => Some(INV55),
            Self::IntraChromosomalStrandSwitch33BreakEnd => Some(INV33),
            _ => None,
        }
    }
}

pub struct BreakEndVariantType {
    base: SvType,
    kind: Kind,
    isTheUpstreamMate: bool,
}

impl BreakEndVariantType {
    pub fn isTheUpstreamMate(&self) -> bool {
        self.isTheUpstreamMate
    }
    pub fn hasApplicableEnd(&self) -> bool {
        false
    }
    pub fn hasApplicableLength(&self) -> bool {
        false
    }

    pub fn getOrderedMates(
        narl: &NovelAdjacencyAndAltHaplotype,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<[Self; 2]> {
        use TypeInferredFromSimpleChimera::*;
        let kind = match narl.getTypeInferredFromSimpleChimera() {
            INTER_CHR_STRAND_SWITCH_55
            | INTER_CHR_STRAND_SWITCH_33
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER
            | INTER_CHR_NO_SS_WITH_LEFT_MATE_SECOND_IN_PARTNER => Kind::InterChromosomeBreakend,
            INTRA_CHR_REF_ORDER_SWAP => Kind::IntraChromosomeRefOrderSwap,
            INTRA_CHR_STRAND_SWITCH_55 | INTRA_CHR_STRAND_SWITCH_33
                if !narl.hasDuplicationAnnotation() =>
            {
                if narl.getStrandSwitch() == StrandSwitch::FORWARD_TO_REVERSE {
                    Kind::IntraChromosomalStrandSwitch55BreakEnd
                } else {
                    Kind::IntraChromosomalStrandSwitch33BreakEnd
                }
            }
            _ => return Err(Failure(69, "Expected a simple breakend adjacency".into())),
        };
        let left = narl.getLeftJustifiedLeftRefLoc();
        let right = narl.getLeftJustifiedRightRefLoc();
        let location = SvType::makeLocationString(
            left.getContig(),
            left.getStart(),
            right.getContig(),
            right.getEnd(),
        );
        let mate =
            |here: &SimpleInterval, there: &SimpleInterval, upstream: bool| -> HtsResult<Self> {
                // Use a single reference query for the REF allele and the local part of ALT.
                let bases = reference.getBases(here)?;
                let refBase = String::from_utf8_lossy(bases.as_ref());
                let refAllele =
                    Allele::create(bases.as_ref(), true).map_err(|e| Failure(3, e.to_string()))?;
                let inserted = Self::extractInsertedSequence(narl, kind, upstream);
                let altAllele =
                    Self::constructAltAllele(narl, kind, &refBase, &inserted, there, upstream)?;
                let extra = match kind.attribute() {
                    Some(key) => vec![(key, true.into())],
                    None => Vec::new(),
                };
                Ok(Self {
                    base: SvType {
                        variantChromosome: here.getContig().to_owned(),
                        variantStart: if upstream {
                            here.getStart()
                        } else {
                            here.getEnd()
                        },
                        variantStop: SvType::NO_APPLICABLE_END,
                        variantId: Self::getIDString(&location, kind, upstream),
                        refAllele,
                        altAllele,
                        svLen: SvType::NO_APPLICABLE_LEN,
                        typeSpecificAttributes: extra,
                        typeName: BREAKEND_STR,
                        applicableEnd: false,
                        applicableLength: false,
                    },
                    kind,
                    isTheUpstreamMate: upstream,
                })
            };
        Ok([mate(left, right, true)?, mate(right, left, false)?])
    }

    fn getIDString(location: &str, kind: Kind, upstream: bool) -> String {
        let sep = INTERVAL_VARIANT_ID_FIELD_SEPARATOR;
        let index = if upstream { 1 } else { 2 };
        match kind.attribute() {
            Some(flag) => format!("{BREAKEND_STR}{sep}{flag}{sep}{location}{sep}{index}"),
            None => format!("{BREAKEND_STR}{sep}{location}{sep}{index}"),
        }
    }

    fn extractInsertedSequence(
        narl: &NovelAdjacencyAndAltHaplotype,
        kind: Kind,
        upstream: bool,
    ) -> Cow<'_, str> {
        let seq = narl.getComplication().getInsertedSequenceForwardStrandRep();
        let reverse = match kind {
            Kind::IntraChromosomeRefOrderSwap => false,
            Kind::InterChromosomeBreakend => match narl.getStrandSwitch() {
                StrandSwitch::NO_SWITCH => false,
                StrandSwitch::FORWARD_TO_REVERSE => !upstream,
                StrandSwitch::REVERSE_TO_FORWARD => upstream,
            },
            _ => !upstream,
        };
        if !reverse || seq.is_empty() {
            return Cow::Borrowed(seq);
        }
        let mut bytes = seq.as_bytes().to_vec();
        SequenceUtil::reverseComplementInPlace(&mut bytes);
        Cow::Owned(
            String::from_utf8(bytes)
                .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()),
        )
    }

    fn constructAltAllele(
        narl: &NovelAdjacencyAndAltHaplotype,
        kind: Kind,
        reference: &str,
        inserted: &str,
        other: &SimpleInterval,
        upstream: bool,
    ) -> HtsResult<Allele> {
        let chrom = other.getContig();
        let end = other.getEnd();
        let first = narl.getTypeInferredFromSimpleChimera()
            == TypeInferredFromSimpleChimera::INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER;
        let allele = match narl.getStrandSwitch() {
            StrandSwitch::FORWARD_TO_REVERSE => format!("{reference}{inserted}]{chrom}:{end}]"),
            StrandSwitch::REVERSE_TO_FORWARD => format!("[{chrom}:{end}[{inserted}{reference}"),
            StrandSwitch::NO_SWITCH if upstream == first => {
                format!("{reference}{inserted}[{chrom}:{end}[")
            }
            StrandSwitch::NO_SWITCH => {
                let pos = if kind == Kind::IntraChromosomeRefOrderSwap {
                    end
                } else {
                    other.getStart()
                };
                format!("]{chrom}:{pos}]{inserted}{reference}")
            }
        };
        Allele::createAlternate(allele).map_err(|e| Failure(3, e.to_string()))
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other.is_some_and(|b| {
            self.kind == b.kind
                && self.isTheUpstreamMate == b.isTheUpstreamMate
                && self.variantId == b.variantId
                && self.svLen == b.svLen
                && self.altAllele == b.altAllele
        })
    }

    pub fn hashCode(&self) -> i32 {
        // The two possible nonempty attribute maps are singletons with Boolean.TRUE.
        let attributes = self
            .kind
            .attribute()
            .map_or(0, |key| JStr::from(key).hashCode() ^ 1231);
        [
            self.altAllele.hashCode(),
            self.svLen,
            attributes,
            i32::from(self.isTheUpstreamMate),
        ]
        .into_iter()
        .fold(
            JStr::from(self.variantId.as_str()).hashCode(),
            |h, field| h.wrapping_mul(31).wrapping_add(field),
        )
    }
}

impl Deref for BreakEndVariantType {
    type Target = SvType;
    fn deref(&self) -> &SvType {
        &self.base
    }
}

impl fmt::Display for BreakEndVariantType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(BREAKEND_STR)
    }
}
