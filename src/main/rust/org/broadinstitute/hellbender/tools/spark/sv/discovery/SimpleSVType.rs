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
        let contig = dictionary.getSequenceByIndex(left.getContig())
            .and_then(|record| record.getSequenceName())
            .ok_or_else(|| Failure(3, format!("Unknown contig ID {}", left.getContig())))?;
        let start = left.midpoint();
        let loc = SimpleInterval::new(Some(contig), start, start)
            .map_err(|e| Failure(3, e.to_string()))?;
        let bases = reference.getBases(&loc)?;
        let reference = Allele::create(bases.as_ref(), true)
            .map_err(|e| Failure(3, e.to_string()))?;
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
        format!("{SYMB_ALT_STRING_DEL}{sep}{IMPRECISE}{sep}{contig}{sep}{}{sep}{}{sep}{}{sep}{}",
            left.getStart(), left.getEnd(), right.getStart(), right.getEnd())
    }
}

impl std::ops::Deref for ImpreciseDeletion {
    type Target = SvType;
    fn deref(&self) -> &Self::Target { &self.0 }
}
