//! Median distance from either end of an alternate-supporting read.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::MEDIAN_READ_POSITON_KEY,
    math_utils::median,
    per_allele_annotation::{PerAlleleAnnotation, Read, Variant},
    read_pos_rank_sum_test::getReadPosition,
    reference_types::HtsResult,
};

const VALUE_FOR_NO_READS: i32 = 50;

pub struct ReadPosition;
impl PerAlleleAnnotation for ReadPosition {
    fn getVcfKey(&self) -> &'static str {
        MEDIAN_READ_POSITON_KEY
    }
    fn getValueForRead(&self, read: &Read, vc: &Variant) -> HtsResult<Option<i32>> {
        Ok(getPosition(read, vc))
    }
    fn aggregate(&self, env: &mut jni::JNIEnv, values: &[i32]) -> HtsResult<i32> {
        if values.is_empty() { Ok(VALUE_FOR_NO_READS) } else { Ok(median(env, values)?) }
    }
}

pub fn getPosition(read: &Read, vc: &Variant) -> Option<i32> {
    if vc.start < read.start || read.end < vc.start {
        return None;
    }
    getReadPosition(read, vc).map(|position| position as i32)
}
