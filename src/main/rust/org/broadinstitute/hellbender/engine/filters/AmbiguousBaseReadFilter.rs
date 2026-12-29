//! AmbiguousBaseReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) fn test(bases: &[u8], fraction: f64, maximum: Option<i32>) -> bool {
    let limit = maximum.unwrap_or_else(|| (f64::from(bases.len() as i32) * fraction) as i32);
    let mut count = 0;
    for &base in bases {
        if !crate::base_utils::isRegularBase(base) {
            count += 1;
            if count > limit { return false; }
        }
    }
    true
}
