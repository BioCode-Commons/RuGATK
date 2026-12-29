//! Header keys and integer INFO values for counts supplied by a caller.
//! Reading an existing gVCF must preserve the original attribute types.
#![allow(non_snake_case)]
use crate::gatk_vcf_constants::{HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute, VariantAttributes};

const KEYS: [&str; 2] = [HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY];

pub const fn getKeyNames() -> &'static [&'static str; 2] {
    &KEYS
}

#[derive(Clone, Copy)]
pub struct HaplotypeFilteringAnnotation {
    pub haplotypesBeforeFiltering: i32,
    pub filteredHaplotypeCount: i32,
}

impl HaplotypeFilteringAnnotation {
    /// Serialize both supplied counts, including zero, as VCF integers.
    pub fn annotate(&self) -> VariantAttributes {
        let mut result = VariantAttributes::new();
        result.insert(KEYS[0].to_owned(), VariantAttribute::Integer(self.haplotypesBeforeFiltering));
        result.insert(KEYS[1].to_owned(), VariantAttribute::Integer(self.filteredHaplotypeCount));
        result
    }
}
