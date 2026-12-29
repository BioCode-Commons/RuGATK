//! FragmentLength metadata and aggregation of caller-supplied integers.

/// Return the rounded median, or zero for an empty slice.
pub fn aggregate(values: &[i32]) -> i32 {
    crate::math_utils::median(values)
}

pub(super) const fn getVcfKey() -> &'static str {
    crate::gatk_vcf_constants::MEDIAN_FRAGMENT_LENGTH_KEY
}
