//! IndelClassify.java. Only FLOW_INDEL_CLASSIFY survives the local context's key filter.
use super::{
    flow_annotator_base::indelClassify,
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    HtsResult, ReferenceContext, VC,
};
use crate::gatk_vcf_constants::FLOW_INDEL_CLASSIFY;

pub(super) struct IndelClassify;

impl VariantAnnotation for IndelClassify {
    fn getKeyNames(&self) -> &'static [&'static str] { &[FLOW_INDEL_CLASSIFY] }
}

impl InfoFieldAnnotation for IndelClassify {
    fn annotate(&mut self, _: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        info.push((FLOW_INDEL_CLASSIFY, indelClassify(vc, false)));
        Ok(())
    }
}
