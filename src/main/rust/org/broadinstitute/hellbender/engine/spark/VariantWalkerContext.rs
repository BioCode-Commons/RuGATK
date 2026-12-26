//! The PrintVariantsSpark projection needs only the driving record.
//! The upstream walker supplies an empty reads context, and the tool
//! never queries the optional reference or auxiliary feature context.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub(crate) struct VariantWalkerContext {
    variant: VariantContext,
}

impl VariantWalkerContext {
    pub(crate) fn new(variant: VariantContext) -> Self {
        Self { variant }
    }
    pub(crate) fn getVariant(self) -> VariantContext {
        self.variant
    }
}
