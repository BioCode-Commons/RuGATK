//! Exact two-sided tail on a normalized FisherStrand table.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    math_utils_native::Log10Math,
};
use commons_math::distribution::HypergeometricDistribution;

pub fn twoSidedPValue([a, b, c, d]: [i32; 4], math: &Log10Math) -> HtsResult<f64> {
    let m = a.wrapping_add(b);
    let n = c.wrapping_add(d);
    let k = a.wrapping_add(c);
    let lo = k.wrapping_sub(n).max(0);
    let hi = k.min(m);
    let support =
        crate::index_range::IndexRange::new(lo, hi.wrapping_add(1)).map_err(|e| Failure(3, e))?;
    if support.size() <= 1 {
        return Ok(1.0);
    }
    let dist = HypergeometricDistribution::new(m.wrapping_add(n), m, k)
        .map_err(|e| Failure(3, e.to_string()))?;
    // After normalization a valid table has <= 400 observations, hence
    // at most 201 possible counts. Reuse the array for the selected tail.
    let size = support.size() as usize;
    let mut scratch = [0.0; 201];
    let mut fallback;
    let logds = if size <= scratch.len() {
        &mut scratch[..size]
    } else {
        fallback = vec![0.0; size];
        &mut fallback[..]
    };
    for (p, x) in logds.iter_mut().zip(lo..=hi) {
        *p = dist.log_probability(x);
    }
    let index = a.wrapping_sub(lo);
    let observed = *logds.get(index as usize).ok_or_else(|| {
        Failure(
            3,
            format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {size}"
    ),
        )
    })?;
    let threshold = observed * (1.0 - 10e-7);
    let log10_e = (math.log10)(std::f64::consts::E);
    let mut keep = 0;
    for i in 0..size {
        if logds[i] <= threshold {
            logds[keep] = logds[i] * log10_e;
            keep += 1;
        }
    }
    let p = (math.pow10)(math.log10SumLog10(&logds[..keep])?);
    Ok(if p > 1.0 { 1.0 } else { p })
}
