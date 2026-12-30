//! Original breakend mate order, bracket orientation and inserted-sequence frame.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatksv_vcf_constants as C, simple_interval::SimpleInterval,
    sv_inferred_type::TypeInferredFromSimpleChimera as EventType,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype, sv_strand_switch::StrandSwitch,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::{
    samtools::util::SequenceUtil,
    variant::variantcontext::{Allele, VariantAttribute},
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BreakEndKind {
    IntraChromosomalStrandSwitch55,
    IntraChromosomalStrandSwitch33,
    IntraChromosomeRefOrderSwap,
    InterChromosome,
}

pub struct BreakEndVariantType {
    base: SvType,
    kind: BreakEndKind,
    isTheUpstreamMate: bool,
}

pub type ReferenceReader<'a> = dyn FnMut(&SimpleInterval) -> HtsResult<Vec<u8>> + 'a;
fn allele(bases: &[u8], reference: bool) -> HtsResult<Allele> {
    Allele::create(bases, reference)
        .map_err(|e| crate::sv_novel_adjacency::failure("java.lang.IllegalArgumentException", e))
}
fn reverseComplement(value: &str) -> String {
    SequenceUtil::reverseComplement(value)
}

impl BreakEndVariantType {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        kind: BreakEndKind,
        chromosome: String,
        position: i32,
        id: String,
        reference: Allele,
        alternate: Allele,
        attributes: BTreeMap<String, VariantAttribute>,
        upstream: bool,
    ) -> Self {
        Self {
            base: SvType {
                variantChromosome: chromosome,
                variantStart: position,
                variantStop: -1,
                variantId: id,
                refAllele: reference,
                altAllele: alternate,
                svLen: -1,
                typeSpecificAttributes: attributes.into_iter().collect(),
                typeName: C::BREAKEND_STR,
                applicableEnd: false,
                applicableLength: false,
            },
            kind,
            isTheUpstreamMate: upstream,
        }
    }
    pub fn isTheUpstreamMate(&self) -> bool {
        self.isTheUpstreamMate
    }
    pub fn kind(&self) -> BreakEndKind {
        self.kind
    }
    pub fn toString(&self) -> &'static str {
        C::BREAKEND_STR
    }
    pub fn hasApplicableEnd(&self) -> bool {
        false
    }
    pub fn hasApplicableLength(&self) -> bool {
        false
    }
    pub fn getOrderedMates(
        kind: BreakEndKind,
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<(Self, Self)> {
        let first = Self::fromAdjacency(kind, adjacency, reference, true)?;
        let second = Self::fromAdjacency(kind, adjacency, reference, false)?;
        Ok((first, second))
    }
    fn fromAdjacency(
        kind: BreakEndKind,
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
        upstream: bool,
    ) -> HtsResult<Self> {
        let left = adjacency.getLeftJustifiedLeftRefLoc();
        let right = adjacency.getLeftJustifiedRightRefLoc();
        let own = if upstream { left } else { right };
        let partner = if upstream { right } else { left };
        let position = if upstream {
            left.getStart()
        } else {
            right.getEnd()
        };
        let id = Self::getIDString(adjacency, upstream);
        // Keep both original getBases calls and their evaluation order. A
        // provider failure on either fetch must not be hidden by a local cache.
        let refAllele = allele(&reference(own)?, true)?;
        let refString = String::from_utf8_lossy(&reference(own)?).into_owned();
        let mut inserted = adjacency
            .getComplication()
            .getInsertedSequenceForwardStrandRep()
            .to_owned();
        let strand = adjacency.getStrandSwitch();
        if matches!(
            kind,
            BreakEndKind::IntraChromosomalStrandSwitch55
                | BreakEndKind::IntraChromosomalStrandSwitch33
        ) {
            if !upstream {
                inserted = reverseComplement(&inserted);
            }
        } else if kind == BreakEndKind::InterChromosome
            && !inserted.is_empty()
            && strand != StrandSwitch::NO_SWITCH
        {
            if upstream != (strand == StrandSwitch::FORWARD_TO_REVERSE) {
                inserted = reverseComplement(&inserted);
            }
        }
        let chromosome = partner.getContig();
        let end = partner.getEnd();
        let alt = match kind {
            BreakEndKind::IntraChromosomalStrandSwitch55 => {
                format!("{refString}{inserted}]{chromosome}:{end}]")
            }
            BreakEndKind::IntraChromosomalStrandSwitch33 => {
                format!("[{chromosome}:{end}[{inserted}{refString}")
            }
            BreakEndKind::IntraChromosomeRefOrderSwap => {
                if upstream {
                    format!("]{chromosome}:{end}]{inserted}{refString}")
                } else {
                    format!("{refString}{inserted}[{chromosome}:{end}[")
                }
            }
            BreakEndKind::InterChromosome => match strand {
                StrandSwitch::NO_SWITCH => {
                    let firstInPartner = adjacency.getTypeInferredFromSimpleChimera()
                        == EventType::INTER_CHR_NO_SS_WITH_LEFT_MATE_FIRST_IN_PARTNER;
                    if upstream == firstInPartner {
                        format!("{refString}{inserted}[{chromosome}:{end}[")
                    } else {
                        format!("]{chromosome}:{}]{inserted}{refString}", partner.getStart())
                    }
                }
                StrandSwitch::FORWARD_TO_REVERSE => {
                    format!("{refString}{inserted}]{chromosome}:{end}]")
                }
                StrandSwitch::REVERSE_TO_FORWARD => {
                    format!("[{chromosome}:{end}[{inserted}{refString}")
                }
            },
        };
        let altAllele = allele(alt.as_bytes(), false)?;
        let mut attributes = BTreeMap::new();
        match kind {
            BreakEndKind::IntraChromosomalStrandSwitch55 => {
                attributes.insert(C::INV55.to_owned(), true.into());
            }
            BreakEndKind::IntraChromosomalStrandSwitch33 => {
                attributes.insert(C::INV33.to_owned(), true.into());
            }
            _ => {}
        }
        Ok(Self::new(
            kind,
            own.getContig().to_owned(),
            position,
            id,
            refAllele,
            altAllele,
            attributes,
            upstream,
        ))
    }
    fn getIDString(adjacency: &NovelAdjacencyAndAltHaplotype, upstream: bool) -> String {
        let left = adjacency.getLeftJustifiedLeftRefLoc();
        let right = adjacency.getLeftJustifiedRightRefLoc();
        let strand = adjacency.getStrandSwitch();
        let inversion =
            if strand == StrandSwitch::NO_SWITCH || left.getContig() != right.getContig() {
                ""
            } else if strand == StrandSwitch::FORWARD_TO_REVERSE {
                C::INV55
            } else {
                C::INV33
            };
        let locations = crate::sv_type::makeLocationString(
            left.getContig(),
            left.getStart(),
            right.getContig(),
            right.getEnd(),
        );
        let prefix = if inversion.is_empty() {
            String::new()
        } else {
            format!("{inversion}_")
        };
        format!("BND_{prefix}{locations}_{}", if upstream { 1 } else { 2 })
    }
}
impl std::ops::Deref for BreakEndVariantType {
    type Target = SvType;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl std::fmt::Display for BreakEndVariantType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.toString())
    }
}

impl BreakEndVariantType {
    pub fn equals(&self, other: Option<&Self>) -> HtsResult<bool> {
        let Some(other) = other else { return Ok(false) };
        if std::ptr::eq(self, other) {
            return Ok(true);
        };
        Ok(self.kind == other.kind
            && self.base.equalsFields(&other.base)?
            && self.isTheUpstreamMate == other.isTheUpstreamMate)
    }
    pub fn hashCode(&self) -> HtsResult<i32> {
        Ok(self
            .base
            .hashCode()?
            .wrapping_mul(31)
            .wrapping_add(i32::from(self.isTheUpstreamMate)))
    }
}
