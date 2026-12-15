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
    crate::gatk_vcf_constants::MEDIAN_MAPPING_QUALITY_KEY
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

#[cfg(feature = "htsjdk-jni")]
pub struct MappingQuality;

#[cfg(feature = "htsjdk-jni")]
impl crate::per_allele_annotation::PerAlleleAnnotation for MappingQuality {
    fn getVcfKey(&self) -> &'static str {
        getVcfKey()
    }
    fn includeRefAllele(&self) -> bool {
        includeRefAllele()
    }
    fn getValueForRead(
        &self, read: &crate::per_allele_annotation::Read, _: &crate::per_allele_annotation::Variant,
    ) -> crate::reference_types::HtsResult<Option<i32>> {
        Ok(Some(read.mapping_quality))
    }
    fn aggregate(&self, env: &mut jni::JNIEnv, values: &[i32]) -> crate::reference_types::HtsResult<i32> {
        match aggregate(values.is_empty()) {
            Some(default) => Ok(default),
            None => Ok(crate::math_utils::median(env, values)?),
        }
    }
}
