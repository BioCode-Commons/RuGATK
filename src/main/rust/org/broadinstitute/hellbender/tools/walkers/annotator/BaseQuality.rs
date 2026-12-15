//! Median base quality at the first reference coordinate of a variant.
#![allow(non_snake_case)]
use crate::{
    base_quality_rank_sum_test::getReadBaseQuality,
    gatk_vcf_constants::MEDIAN_BASE_QUALITY_KEY,
    math_utils::median,
    per_allele_annotation::{PerAlleleAnnotation, Read, Variant},
    read_utils::getReadBaseQualityAtReferenceCoordinate,
    reference_types::HtsResult,
};

pub struct BaseQuality;
impl PerAlleleAnnotation for BaseQuality {
    fn getVcfKey(&self) -> &'static str {
        MEDIAN_BASE_QUALITY_KEY
    }
    fn includeRefAllele(&self) -> bool {
        true
    }
    fn getValueForRead(&self, read: &Read, vc: &Variant) -> HtsResult<Option<i32>> {
        getBaseQuality(read, vc)
    }
    fn aggregate(&self, env: &mut jni::JNIEnv, values: &[i32]) -> HtsResult<i32> {
        if values.is_empty() { Ok(0) } else { Ok(median(env, values)?) }
    }
}

pub fn getBaseQuality(read: &Read, vc: &Variant) -> HtsResult<Option<i32>> {
    let quality = getReadBaseQualityAtReferenceCoordinate(
        read.start, read.end, read.cigar, read.qualities, vc.start,
    )?;
    // Every signed byte is exactly integral, so FastMath.round is the identity.
    Ok(getReadBaseQuality(quality).map(|q| q as i32))
}
