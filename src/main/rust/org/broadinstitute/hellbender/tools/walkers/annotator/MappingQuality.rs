//! Median mapping quality of reads supporting each reference or alternate allele.
#![allow(non_snake_case)]

const VALUE_FOR_NO_READS: i32 = 60;

/// A populated list must first go through the original Guava Ints.toArray,
/// then MathUtils.median. Absence selects that continuation at the caller.
pub fn aggregate(is_empty: bool) -> Option<i32> {
    is_empty.then_some(VALUE_FOR_NO_READS)
}

pub fn includeRefAllele() -> bool {
    true
}

pub fn getVcfKey() -> &'static str {
    crate::per_allele_annotation::PerAlleleAnnotation::MappingQuality.getVcfKey()
}

/// These calls must remain in MappingQuality.getValueForRead for a custom
/// GATKRead implementation to observe the caller, order and exceptions.
#[derive(Debug)]
pub enum ReadCall {
    RequireRead,
    GetMappingQuality,
    OptionalIntOf,
}

pub fn getValueForRead() -> [ReadCall; 3] {
    [
        ReadCall::RequireRead,
        ReadCall::GetMappingQuality,
        ReadCall::OptionalIntOf,
    ]
}
