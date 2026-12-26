//! IndelLength.java. Only FLOW_INDEL_LENGTH survives the local context's key filter.
use super::{
    flow_annotator_base::indelClassify,
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    HtsResult, ReferenceContext, VC,
};
use crate::gatk_vcf_constants::FLOW_INDEL_LENGTH;

pub(super) struct IndelLength;

impl VariantAnnotation for IndelLength {
    fn getKeyNames(&self) -> &'static [&'static str] { &[FLOW_INDEL_LENGTH] }
}

impl InfoFieldAnnotation for IndelLength {
    fn annotate(&mut self, _: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        info.push((FLOW_INDEL_LENGTH, indelClassify(vc, true)));
        Ok(())
    }
}
