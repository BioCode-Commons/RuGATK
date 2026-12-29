//! Exact, case-sensitive matching of the semicolon-separated record IDs.
#![allow(non_snake_case)]
use crate::{counting_variant_filter::NamedVariantFilter, variant_filter::VariantFilter};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use std::collections::HashSet;

pub struct VariantIDsVariantFilter {
    includeIDs: HashSet<String>,
}

impl VariantIDsVariantFilter {
    pub fn new(keepIDs: HashSet<String>) -> Self {
        Self { includeIDs: keepIDs }
    }
}

impl VariantFilter for VariantIDsVariantFilter {
    fn test(&self, vc: &VariantContext) -> bool {
        // String.split(";") drops trailing empty tokens, including every
        // token of an all-separator input. An empty input has one empty ID.
        let raw = vc.getID();
        let ids = raw.trim_end_matches(';');
        (raw.is_empty() || !ids.is_empty())
            && ids.split(';').any(|id| self.includeIDs.contains(id))
    }
}

impl From<VariantIDsVariantFilter> for NamedVariantFilter {
    fn from(filter: VariantIDsVariantFilter) -> Self {
        Self::Custom("VariantIDsVariantFilter".into(), std::rc::Rc::new(filter))
    }
}
