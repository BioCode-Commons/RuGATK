//! Minimum aligned length over supporting alignments.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants as C,
    structural_variant_filter::StructuralVariantFilter,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub struct SVAlignmentLengthFilter {
    threshold: i32,
}

impl SVAlignmentLengthFilter {
    pub fn new(threshold: i32) -> Self { Self { threshold } }
}

impl StructuralVariantFilter for SVAlignmentLengthFilter {
    fn getName(&self) -> &'static str {
        C::ASSEMBLY_BASED_VARIANT_ALN_LENGTH_FILTER_KEY
    }

    fn test(&self, variantContext: &VariantContext) -> HtsResult<bool> {
        if !variantContext.hasAttribute(C::CONTIG_NAMES) {
            return Ok(true);
        }
        let alnLength = variantContext.getAttributeAsInt(C::MAX_ALIGN_LENGTH, 0)
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(alnLength >= self.threshold)
    }
}
