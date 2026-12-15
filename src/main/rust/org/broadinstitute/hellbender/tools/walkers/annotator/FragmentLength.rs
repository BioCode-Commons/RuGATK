//! Median absolute insert size for reads assigned to each allele.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::MEDIAN_FRAGMENT_LENGTH_KEY,
    math_utils::median,
    per_allele_annotation::{PerAlleleAnnotation, Read, Variant},
    reference_types::HtsResult,
};

pub struct FragmentLength;
impl PerAlleleAnnotation for FragmentLength {
    fn getVcfKey(&self) -> &'static str {
        MEDIAN_FRAGMENT_LENGTH_KEY
    }
    fn includeRefAllele(&self) -> bool {
        true
    }
    fn getValueForRead(&self, read: &Read, _: &Variant) -> HtsResult<Option<i32>> {
        Ok(Some(read.fragment_length.wrapping_abs()))
    }
    fn aggregate(&self, env: &mut jni::JNIEnv, values: &[i32]) -> HtsResult<i32> {
        if values.is_empty() { Ok(0) } else { Ok(median(env, values)?) }
    }
}
