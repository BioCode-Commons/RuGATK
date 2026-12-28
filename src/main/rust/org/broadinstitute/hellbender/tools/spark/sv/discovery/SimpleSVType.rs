//! Symbolic alleles for simple events and interval-based imprecise deletions.
#![allow(non_snake_case)]
use crate::{
    evidence_target_link::EvidenceTargetLink,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{
        DUP_TAN_CONTRACTION_INTERNAL_ID_START_STRING, DUP_TAN_CONTRACTION_STRING,
        DUP_TAN_EXPANSION_INTERNAL_ID_START_STRING, DUP_TAN_EXPANSION_STRING, IMPRECISE,
        INTERVAL_VARIANT_ID_FIELD_SEPARATOR, SYMB_ALT_STRING_DEL, SYMB_ALT_STRING_DUP,
        SYMB_ALT_STRING_INS,
    },
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    sv_interval::SVInterval,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, variant::variantcontext::Allele};
use rupicard_jdk::java::lang::j_str::JStr;

pub fn createBracketedSymbAlleleString(symbol: &str) -> String {
    format!("<{symbol}>")
}

pub enum SimpleSVType {
    Deletion(SvType),
    Insertion(SvType),
    Inversion(SvType),
    DuplicationTandem(SvType),
}

impl SimpleSVType {
    pub fn inversion(
        n: &NovelAdjacencyAndAltHaplotype,
        svLength: i32,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Self> {
        use crate::{
            gatksv_vcf_constants::{INV33, INV55, SYMB_ALT_STRING_INV},
            sv_strand_switch::StrandSwitch,
        };
        let left = n.getLeftJustifiedLeftRefLoc();
        let right = n.getLeftJustifiedRightRefLoc();
        let marker = if n.getStrandSwitch() == StrandSwitch::FORWARD_TO_REVERSE {
            INV55
        } else {
            INV33
        };
        let location = SvType::makeLocationString(
            left.getContig(),
            left.getStart(),
            right.getContig(),
            right.getEnd(),
        );
        let bases = reference.getBases(left)?;
        let refAllele =
            Allele::create(bases.as_ref(), true).map_err(|e| Failure(3, e.to_string()))?;
        let altAllele =
            Allele::createAlternate(createBracketedSymbAlleleString(SYMB_ALT_STRING_INV))
                .map_err(|e| Failure(3, e.to_string()))?;
        Ok(Self::Inversion(SvType {
            variantChromosome: left.getContig().to_owned(),
            variantStart: left.getStart(),
            variantStop: right.getEnd(),
            variantId: format!("{marker}{INTERVAL_VARIANT_ID_FIELD_SEPARATOR}{location}"),
            refAllele,
            altAllele,
            svLen: svLength,
            typeSpecificAttributes: vec![(marker, true.into())],
            typeName: SYMB_ALT_STRING_INV,
            applicableEnd: true,
            applicableLength: true,
        }))
    }

    pub fn deletion(
        n: &NovelAdjacencyAndAltHaplotype,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Self> {
        let loc = n.getLeftJustifiedLeftRefLoc();
        let end = n.getLeftJustifiedRightRefLoc().getEnd();
        let length = n.getDistanceBetweenNovelAdjacencies().wrapping_neg();
        let tandem = n.hasDuplicationAnnotation();
        let id = if tandem {
            DUP_TAN_CONTRACTION_INTERNAL_ID_START_STRING
        } else {
            SYMB_ALT_STRING_DEL
        };
        let mut v = Self::new(
            loc,
            end,
            SYMB_ALT_STRING_DEL,
            length,
            reference,
            id,
            loc.getStart(),
            end,
        )?;
        if tandem {
            v.typeSpecificAttributes
                .push((DUP_TAN_CONTRACTION_STRING, true.into()));
        }
        Ok(Self::Deletion(v))
    }

    pub fn duplicationTandem(
        n: &NovelAdjacencyAndAltHaplotype,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Self> {
        let loc = n.getLeftJustifiedLeftRefLoc();
        let dup = n
            .getComplication()
            .smallDuplicationDetails()
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.ClassCastException: expected small duplication".into(),
                )
            })?;
        let span = dup.getDupSeqRepeatUnitRefSpan();
        let mut v = Self::new(
            loc,
            loc.getStart(),
            SYMB_ALT_STRING_DUP,
            n.getLengthForDupTandemExpansion()?,
            reference,
            DUP_TAN_EXPANSION_INTERNAL_ID_START_STRING,
            span.getStart(),
            span.getEnd(),
        )?;
        v.typeSpecificAttributes
            .push((DUP_TAN_EXPANSION_STRING, true.into()));
        Ok(Self::DuplicationTandem(v))
    }

    pub fn insertion(
        n: &NovelAdjacencyAndAltHaplotype,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Self> {
        let fat;
        let loc = if n.isCandidateForFatInsertion() {
            fat = n.getIntervalForFatInsertion()?;
            &fat
        } else {
            n.getLeftJustifiedLeftRefLoc()
        };
        let length = if n.hasDuplicationAnnotation() {
            n.getLengthForDupTandemExpansion()?
        } else {
            n.getComplication()
                .getInsertedSequenceForwardStrandRep()
                .encode_utf16()
                .count() as i32
        };
        Self::new(
            loc,
            loc.getEnd(),
            SYMB_ALT_STRING_INS,
            length,
            reference,
            SYMB_ALT_STRING_INS,
            loc.getStart(),
            loc.getEnd(),
        )
        .map(Self::Insertion)
    }

    fn new(
        loc: &SimpleInterval,
        end: i32,
        symbol: &'static str,
        length: i32,
        reference: &impl ReferenceSparkSource,
        id: &str,
        idStart: i32,
        idEnd: i32,
    ) -> HtsResult<SvType> {
        let chrom = loc.getContig();
        let start = loc.getStart();
        let location = SvType::makeLocationString(chrom, idStart, chrom, idEnd);
        let bases = reference.getBases(loc)?;
        let refAllele =
            Allele::create(bases.as_ref(), true).map_err(|e| Failure(3, e.to_string()))?;
        let altAllele = Allele::createAlternate(createBracketedSymbAlleleString(symbol))
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(SvType {
            variantChromosome: chrom.to_owned(),
            variantStart: start,
            variantStop: end,
            variantId: format!("{id}{INTERVAL_VARIANT_ID_FIELD_SEPARATOR}{location}"),
            refAllele,
            altAllele,
            svLen: length,
            typeSpecificAttributes: Vec::new(),
            typeName: symbol,
            applicableEnd: true,
            applicableLength: true,
        })
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other.is_some_and(|b| {
            std::mem::discriminant(self) == std::mem::discriminant(b)
                && self.svLen == b.svLen
                && self.variantId == b.variantId
                && self.altAllele == b.altAllele
                && self.typeSpecificAttributes == b.typeSpecificAttributes
        })
    }

    pub fn hashCode(&self) -> i32 {
        // Inversions and tandem duplications carry one Boolean.TRUE entry.
        let attributes = self
            .typeSpecificAttributes
            .first()
            .map_or(0, |(name, _)| JStr::from(*name).hashCode() ^ 1231);
        [self.altAllele.hashCode(), self.svLen, attributes]
            .into_iter()
            .fold(JStr::from(self.variantId.as_str()).hashCode(), |h, v| {
                h.wrapping_mul(31).wrapping_add(v)
            })
    }
}

impl std::ops::Deref for SimpleSVType {
    type Target = SvType;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Deletion(v)
            | Self::Insertion(v)
            | Self::Inversion(v)
            | Self::DuplicationTandem(v) => v,
        }
    }
}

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
        let alternate =
            Allele::createAlternate(createBracketedSymbAlleleString(SYMB_ALT_STRING_DEL))
                .map_err(|e| Failure(3, e.to_string()))?;
        Ok(Self(SvType {
            variantChromosome: contig.to_owned(),
            variantStart: start,
            variantStop: right.midpoint(),
            variantId: Self::getIDString(contig, left, right),
            refAllele: reference,
            altAllele: alternate,
            svLen: svLength,
            typeSpecificAttributes: vec![(IMPRECISE, true.into())],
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
