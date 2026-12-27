//! The non-JNI predicate used by AnnotatedVariantProducer.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait StructuralVariantFilter {
    fn getName(&self) -> &'static str;
    fn test(&self, variantContext: &VariantContext) -> HtsResult<bool>;
}
