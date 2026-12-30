//! SimpleSVType.ImpreciseDeletion. The input intervals are SVIntervals,
//! whose stored endpoints are used unchanged in GATK's internal ID.
#![allow(non_snake_case)]
use crate::{
    evidence_target_link::EvidenceTargetLink,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{IMPRECISE, INTERVAL_VARIANT_ID_FIELD_SEPARATOR, SYMB_ALT_STRING_DEL},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    sv_interval::SVInterval,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, variant::variantcontext::Allele};

pub struct ImpreciseDeletion(SvType);

impl ImpreciseDeletion {
    pub fn new(
        evidenceTargetLink: &EvidenceTargetLink,
        svLength: i32,
        dictionary: &SAMSequenceDictionary,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Self> {
        let pair = evidenceTargetLink.getPairedStrandedIntervals();
        let left = pair.getLeft().getInterval();
        let right = pair.getRight().getInterval();
        // ReadMetadata.getContigName uses the original header's sequence dictionary.
        let contig = dictionary
            .getSequenceByIndex(left.getContig())
            .and_then(|record| record.getSequenceName())
            .ok_or_else(|| Failure(3, format!("Unknown contig ID {}", left.getContig())))?;
        let start = left.midpoint();
        let loc = SimpleInterval::new(Some(contig), start, start)
            .map_err(|e| Failure(3, e.to_string()))?;
        let bases = reference.getBases(&loc)?;
        let reference =
            Allele::create(bases.as_ref(), true).map_err(|e| Failure(3, e.to_string()))?;
        let alternate = Allele::createAlternate(format!("<{SYMB_ALT_STRING_DEL}>"))
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(Self(SvType {
            variantChromosome: contig.to_owned(),
            variantStart: start,
            variantStop: right.midpoint(),
            variantId: Self::getIDString(contig, left, right),
            refAllele: reference,
            altAllele: alternate,
            svLen: svLength,
            typeSpecificAttributes: vec![(IMPRECISE.to_owned(), true.into())],
            typeName: SYMB_ALT_STRING_DEL,
            applicableEnd: true,
            applicableLength: true,
        }))
    }

    fn getIDString(contig: &str, left: SVInterval, right: SVInterval) -> String {
        let sep = INTERVAL_VARIANT_ID_FIELD_SEPARATOR;
        format!(
            "{SYMB_ALT_STRING_DEL}{sep}{IMPRECISE}{sep}{contig}{sep}{}{sep}{}{sep}{}{sep}{}",
            left.getStart(),
            left.getEnd(),
            right.getStart(),
            right.getEnd()
        )
    }
}

impl std::ops::Deref for ImpreciseDeletion {
    type Target = SvType;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

use crate::{
    gatksv_vcf_constants as C,
    sv_break_end_type::ReferenceReader,
    sv_breakpoint_complications::ComplicationKind,
    sv_novel_adjacency::{failure as typed_failure, NovelAdjacencyAndAltHaplotype},
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;
use std::collections::BTreeMap;

pub fn createBracketedSymbAlleleString(symbol: &str) -> String {
    format!("<{symbol}>")
}
fn locations(adjacency: &NovelAdjacencyAndAltHaplotype) -> String {
    let left = adjacency.getLeftJustifiedLeftRefLoc();
    let right = adjacency.getLeftJustifiedRightRefLoc();
    crate::sv_type::makeLocationString(
        left.getContig(),
        left.getStart(),
        right.getContig(),
        right.getEnd(),
    )
}
fn makeSimple(
    adjacency: &NovelAdjacencyAndAltHaplotype,
    end: i32,
    id: String,
    refWindow: &SimpleInterval,
    symbol: &'static str,
    reference: &mut ReferenceReader<'_>,
    length: impl FnOnce() -> HtsResult<i32>,
    attributes: BTreeMap<String, VariantAttribute>,
) -> HtsResult<SvType> {
    // Original super-constructor arguments fetch/create REF and ALT before
    // evaluating the length expression, which may reject an invalid subtype.
    let refAllele = Allele::create(reference(refWindow)?, true)
        .map_err(|e| typed_failure("java.lang.IllegalArgumentException", e))?;
    let altAllele = Allele::createAlternate(createBracketedSymbAlleleString(symbol))
        .map_err(|e| typed_failure("java.lang.IllegalArgumentException", e))?;
    let svLen = length()?;
    let left = adjacency.getLeftJustifiedLeftRefLoc();
    Ok(SvType {
        variantChromosome: left.getContig().to_owned(),
        variantStart: left.getStart(),
        variantStop: end,
        variantId: id,
        refAllele,
        altAllele,
        svLen,
        typeSpecificAttributes: attributes.into_iter().collect(),
        typeName: symbol,
        applicableEnd: true,
        applicableLength: true,
    })
}

macro_rules! simpleType {
    ($name:ident, $symbol:expr) => {
        pub struct $name(SvType);
        impl From<$name> for SvType {
            fn from(value: $name) -> Self {
                value.0
            }
        }
        impl $name {
            #[allow(clippy::too_many_arguments)]
            pub fn fromFields(
                chromosome: String,
                start: i32,
                stop: i32,
                id: String,
                reference: Allele,
                alternate: Allele,
                length: i32,
                attributes: BTreeMap<String, VariantAttribute>,
            ) -> Self {
                Self(SvType {
                    variantChromosome: chromosome,
                    variantStart: start,
                    variantStop: stop,
                    variantId: id,
                    refAllele: reference,
                    altAllele: alternate,
                    svLen: length,
                    typeSpecificAttributes: attributes.into_iter().collect(),
                    typeName: $symbol,
                    applicableEnd: true,
                    applicableLength: true,
                })
            }
            pub fn toString(&self) -> &'static str {
                $symbol
            }
            pub fn equals(&self, other: Option<&Self>) -> HtsResult<bool> {
                let Some(other) = other else { return Ok(false) };
                if std::ptr::eq(self, other) {
                    return Ok(true);
                };
                self.0.equalsFields(&other.0)
            }
        }
        impl std::ops::Deref for $name {
            type Target = SvType;
            fn deref(&self) -> &SvType {
                &self.0
            }
        }
        impl std::fmt::Display for $name {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.toString())
            }
        }
    };
}
simpleType!(Deletion, C::SYMB_ALT_STRING_DEL);
simpleType!(Insertion, C::SYMB_ALT_STRING_INS);
simpleType!(DuplicationTandem, C::SYMB_ALT_STRING_DUP);
simpleType!(DuplicationInverted, C::SYMB_ALT_STRING_INVDUP);
simpleType!(Inversion, C::SYMB_ALT_STRING_INV);

impl Deletion {
    pub fn new(
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<Self> {
        let duplicated = adjacency.hasDuplicationAnnotation();
        let prefix = if duplicated {
            "DEL-DUPLICATION-TANDEM-CONTRACTION"
        } else {
            "DEL"
        };
        let mut attributes = BTreeMap::new();
        if duplicated {
            attributes.insert(C::DUP_TAN_CONTRACTION_STRING.to_owned(), true.into());
        }
        makeSimple(
            adjacency,
            adjacency.getLeftJustifiedRightRefLoc().getEnd(),
            format!("{prefix}_{}", locations(adjacency)),
            adjacency.getLeftJustifiedLeftRefLoc(),
            C::SYMB_ALT_STRING_DEL,
            reference,
            || {
                Ok(adjacency
                    .getDistanceBetweenNovelAdjacencies()
                    .wrapping_neg())
            },
            attributes,
        )
        .map(Self)
    }
}
impl Insertion {
    pub fn new(
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<Self> {
        let left = adjacency.getLeftJustifiedLeftRefLoc();
        let fat = adjacency.isCandidateForFatInsertion();
        let end = if fat {
            adjacency.getLeftJustifiedRightRefLoc().getEnd()
        } else {
            left.getStart()
        };
        let loc = if fat {
            locations(adjacency)
        } else {
            crate::sv_type::makeLocationString(
                left.getContig(),
                left.getStart(),
                left.getContig(),
                left.getStart(),
            )
        };
        let window = if fat {
            adjacency.getIntervalForFatInsertion()?
        } else {
            left.clone()
        };
        makeSimple(
            adjacency,
            end,
            format!("INS_{loc}"),
            &window,
            C::SYMB_ALT_STRING_INS,
            reference,
            || {
                if adjacency.hasDuplicationAnnotation() {
                    adjacency.getLengthForDupTandemExpansion()
                } else {
                    Ok(adjacency
                        .getComplication()
                        .getInsertedSequenceForwardStrandRep()
                        .encode_utf16()
                        .count() as i32)
                }
            },
            BTreeMap::new(),
        )
        .map(Self)
    }
}
impl DuplicationTandem {
    pub fn new(
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<Self> {
        let unit = &adjacency.smallDuplication()?.repeatUnitRefSpan;
        let location = crate::sv_type::makeLocationString(
            unit.getContig(),
            unit.getStart(),
            unit.getContig(),
            unit.getEnd(),
        );
        let mut attributes = BTreeMap::new();
        attributes.insert(C::DUP_TAN_EXPANSION_STRING.to_owned(), true.into());
        let left = adjacency.getLeftJustifiedLeftRefLoc();
        makeSimple(
            adjacency,
            left.getStart(),
            format!("INS-DUPLICATION-TANDEM-EXPANSION_{location}"),
            left,
            C::SYMB_ALT_STRING_DUP,
            reference,
            || adjacency.getLengthForDupTandemExpansion(),
            attributes,
        )
        .map(Self)
    }
}
impl DuplicationInverted {
    pub fn new(
        adjacency: &NovelAdjacencyAndAltHaplotype,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<Self> {
        let left = adjacency.getLeftJustifiedLeftRefLoc();
        makeSimple(
            adjacency,
            left.getStart(),
            format!(
                "INS-DUPLICATION-INVERTED-EXPANSION_{}",
                locations(adjacency)
            ),
            left,
            C::SYMB_ALT_STRING_INVDUP,
            reference,
            || {
                let complication = adjacency.getComplication();
                if complication.kind != ComplicationKind::InvertedDuplication {
                    return Err(typed_failure(
                        "java.lang.ClassCastException",
                        format!(
                            "{} cannot be cast to InvertedDuplicationBreakpointComplications",
                            complication.kind.className()
                        ),
                    ));
                }
                complication
                    .duplication
                    .as_ref()
                    .map(|d| d.repeatUnitRefSpan.size())
                    .ok_or_else(|| {
                        typed_failure(
                            "java.lang.NullPointerException",
                            "missing duplication annotation",
                        )
                    })
            },
            BTreeMap::new(),
        )
        .map(Self)
    }
}
impl Inversion {
    pub fn new(
        adjacency: &NovelAdjacencyAndAltHaplotype,
        length: i32,
        reference: &mut ReferenceReader<'_>,
    ) -> HtsResult<Self> {
        let flag = if adjacency.getStrandSwitch()
            == crate::sv_strand_switch::StrandSwitch::FORWARD_TO_REVERSE
        {
            C::INV55
        } else {
            C::INV33
        };
        let mut attributes = BTreeMap::new();
        attributes.insert(flag.to_owned(), true.into());
        makeSimple(
            adjacency,
            adjacency.getLeftJustifiedRightRefLoc().getEnd(),
            format!("{flag}_{}", locations(adjacency)),
            adjacency.getLeftJustifiedLeftRefLoc(),
            C::SYMB_ALT_STRING_INV,
            reference,
            || Ok(length),
            attributes,
        )
        .map(Self)
    }
}
