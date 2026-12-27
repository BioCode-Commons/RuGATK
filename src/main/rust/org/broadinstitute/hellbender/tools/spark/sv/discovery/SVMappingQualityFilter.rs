//! Minimum mapping quality of the best supporting alignment.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants as C,
    structural_variant_filter::StructuralVariantFilter,
    sv_annotation_utils::getAttributeAsStringList,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub struct SVMappingQualityFilter {
    threshold: i32,
}

impl SVMappingQualityFilter {
    pub fn new(threshold: i32) -> Self { Self { threshold } }
}

impl StructuralVariantFilter for SVMappingQualityFilter {
    fn getName(&self) -> &'static str {
        C::ASSEMBLY_BASED_VARIANT_MQ_FILTER_KEY
    }

    fn test(&self, variantContext: &VariantContext) -> HtsResult<bool> {
        if !variantContext.hasAttribute(C::CONTIG_NAMES) {
            return Ok(true);
        }
        let mut maxMQ = 0;
        // Integer.valueOf is evaluated for every entry, even after a passing
        // value. A malformed later entry must not be silently accepted.
        for mapQual in getAttributeAsStringList(variantContext, C::MAPPING_QUALITIES) {
            let integer = parseInt(&JStr::from(mapQual.as_str())).map_err(|_| {
                Failure(3, format!("java.lang.NumberFormatException: For input string: \"{mapQual}\""))
            })?;
            maxMQ = maxMQ.max(integer);
        }
        Ok(maxMQ >= self.threshold)
    }
}
