//! Arithmetic inside StrandOddsRatio.calculateSOR, after the original integer pseudocounts.

/// The symmetric sum must retain the four divisions of the release expression.
pub fn symmetric_ratio(t00: f64, t01: f64, t11: f64, t10: f64) -> f64 {
    (t00 / t01) * (t11 / t10) + (t01 / t00) * (t10 / t11)
}

/// Both inputs are Java int strand counts converted to double and increased by one.
pub fn strand_ratio(first: f64, second: f64) -> f64 {
    first.min(second) / first.max(second)
}

#[cfg(feature = "native-genotypes")]
pub mod native {
    #[allow(non_snake_case)]
    pub fn calculateSOR(table: [i32; 4], log: fn(f64) -> f64) -> f64 {
        let [a, b, c, d] = table.map(|x| f64::from(x) + 1.0);
        log(super::symmetric_ratio(a, b, d, c))
            + log(super::strand_ratio(a, b))
            - log(super::strand_ratio(c, d))
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn calculateSOR(env: &mut jni::JNIEnv, table: [i32; 4]) -> jni::errors::Result<f64> {
    use crate::natural_log_utils::unary;
    let [t00, t01, t10, t11] = table.map(|x| f64::from(x) + 1.0);
    let ratio = symmetric_ratio(t00, t01, t11, t10);
    let refRatio = strand_ratio(t00, t01);
    let altRatio = strand_ratio(t10, t11);
    Ok(unary(env, "log", ratio)? + unary(env, "log", refRatio)? - unary(env, "log", altRatio)?)
}
