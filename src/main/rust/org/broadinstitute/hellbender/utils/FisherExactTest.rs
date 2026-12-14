//! Integer support and two-sided tail selection of GATK's Fisher exact test.
#![allow(non_snake_case)]

pub fn support(m: i32, n: i32, k: i32) -> (i32, i32) {
    (k.wrapping_sub(n).max(0), k.min(m))
}

/// Compact the original Apache Commons Math log probabilities in encounter order.
/// IndexRange.mapToDouble allocates this array for this invocation alone.
pub fn twoSidedPValue(logds: &mut [f64], observed: f64, log10_e: f64) -> usize {
    const REL_ERR: f64 = 1.0 - 10e-7;
    let threshold = observed * REL_ERR;
    let mut count = 0;
    for i in 0..logds.len() {
        let value = logds[i];
        if value <= threshold {
            logds[count] = crate::math_utils::logToLog10(value, log10_e);
            count += 1;
        }
    }
    count
}
