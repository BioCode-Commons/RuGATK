//! GcContent.java, on the expanded VariantAnnotator reference window.
use super::{
    flow_annotator_base::gcContent,
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    HtsResult, ReferenceContext, VC,
};
use crate::gatk_vcf_constants::FLOW_GC_CONTENT;

#[derive(Default)]
pub(super) struct GcContent {
    warned: bool,
}

impl VariantAnnotation for GcContent {
    fn getKeyNames(&self) -> &'static [&'static str] { &[FLOW_GC_CONTENT] }
}

impl InfoFieldAnnotation for GcContent {
    fn annotate(&mut self, reference: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        if let Some(content) = gcContent(vc, reference)? {
            info.push((FLOW_GC_CONTENT, content));
        } else if !self.warned && crate::command_line_program_native::warnEnabled() {
            eprintln!("WARN  GcContent - gcContent will not be calculated at position {}:{} because the variant is too close to the edge of the chromosome", vc.getContig(), vc.getStart());
            self.warned = true;
        }
        Ok(())
    }
}
