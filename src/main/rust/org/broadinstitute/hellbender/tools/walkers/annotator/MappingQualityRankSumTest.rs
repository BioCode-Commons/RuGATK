//! Mapping quality accessor and INFO key for the shared rank-sum test.
use crate::{
    gatk_vcf_constants::MAP_QUAL_RANK_SUM_KEY,
    variant_annotator_engine_native::reads::AnnotationRead,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[MAP_QUAL_RANK_SUM_KEY]
}

// A borrowed read is always non-null. Like the upstream accessor, this
// operation does not require an alignment or a reference lookup.
pub(super) fn getElementForRead(
    read: &impl AnnotationRead, _vc: &VariantContext,
) -> Option<f64> {
    Some(f64::from(read.getMappingQuality()))
}
