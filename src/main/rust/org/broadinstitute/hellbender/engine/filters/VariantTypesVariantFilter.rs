//! Membership in a set of HTSJDK record types.
#![allow(non_snake_case)]
use crate::{counting_variant_filter::NamedVariantFilter, variant_filter::VariantFilter};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantContext, VariantType};

pub struct VariantTypesVariantFilter {
    sampleTypes: [bool; VariantType::values().len()],
    ignoreNonRef: bool,
}

impl VariantTypesVariantFilter {
    pub fn new(includeTypes: impl IntoIterator<Item = VariantType>) -> Self {
        Self::with_ignore_non_ref(includeTypes, false)
    }

    pub fn with_ignore_non_ref(
        includeTypes: impl IntoIterator<Item = VariantType>,
        ignoreNonRef: bool,
    ) -> Self {
        let mut sampleTypes = [false; VariantType::values().len()];
        for ty in includeTypes {
            sampleTypes[ty.ordinal() as usize] = true;
        }
        Self { sampleTypes, ignoreNonRef }
    }
}

impl VariantFilter for VariantTypesVariantFilter {
    fn test(&self, vc: &VariantContext) -> bool {
        let ty = vc.getTypeIgnoringNonRef(self.ignoreNonRef);
        self.sampleTypes[ty.ordinal() as usize]
    }
}

impl From<VariantTypesVariantFilter> for NamedVariantFilter {
    fn from(filter: VariantTypesVariantFilter) -> Self {
        Self::Custom("VariantTypesVariantFilter".into(), std::rc::Rc::new(filter))
    }
}
