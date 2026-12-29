//! ReadPosition metadata and aggregation of caller-supplied integers.

const VALUE_FOR_NO_READS: i32 = 50;

/// Return the rounded median, or 50 for an empty slice.
pub fn aggregate(values: &[i32]) -> i32 {
    match values {
        [] => VALUE_FOR_NO_READS,
        _ => crate::math_utils::median(values),
    }
}

pub(super) const fn getVcfKey() -> &'static str {
    crate::gatk_vcf_constants::MEDIAN_READ_POSITON_KEY
}
