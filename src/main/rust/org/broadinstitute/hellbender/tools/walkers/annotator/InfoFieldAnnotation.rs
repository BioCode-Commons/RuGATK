//! The site-level fields produced by an annotation are appended in place.
use super::{variant_annotation::VariantAnnotation, HtsResult, ReferenceContext, VC};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;

pub(super) type Fields = Vec<(&'static str, VariantAttribute)>;

pub(super) trait InfoFieldAnnotation: VariantAnnotation {
    fn annotate(
        &mut self,
        reference: Option<&mut ReferenceContext>,
        vc: &VC,
        info: &mut Fields,
    ) -> HtsResult<()>;
}
