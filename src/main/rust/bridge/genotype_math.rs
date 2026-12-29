//! Numerical primitives shared by the library and the standalone text protocol.

/// SSE is part of the x86-64 ABI. Use the same estimate as the Java 17
/// x86 log10 range reduction, which can differ from a rounded division.
#[cfg(target_arch = "x86_64")]
#[inline]
pub fn reciprocal_estimate(mantissa: f32) -> f32 {
    use std::arch::x86_64::{_mm_cvtss_f32, _mm_rcp_ss, _mm_set_ss};
    // SAFETY: x86-64 guarantees SSE. These instructions access registers only.
    unsafe { _mm_cvtss_f32(_mm_rcp_ss(_mm_set_ss(mantissa))) }
}

pub(crate) fn java_int(value: u32) -> Result<i32, String> {
    i32::try_from(value).map_err(|_| "argument exceeds the Java int range".into())
}

fn negative_k_result(n: i32, k: i32) -> Option<i64> {
    // The Commons Math 3.5 worker checks n >= k and n >= 0 only. For
    // negative k its k == n - 1 shortcut precedes the empty product.
    if n >= 0 && k < 0 {
        Some(if k == n - 1 { 0 } else { 1 })
    } else {
        None
    }
}

// Commons Math's MessageFormat groups integers in the US locale.
pub(crate) fn grouped(value: i32) -> String {
    let mut text = value.to_string();
    let mut i = text.len();
    while i > 3 + usize::from(value < 0) {
        i -= 3;
        text.insert(i, ',');
    }
    text
}

fn binomial_error(n: i32, k: i32, error: commons_math::error::MathError) -> String {
    // checkBinomial checks k > n first, including when n is negative.
    if k > n {
        format!(
            "org.apache.commons.math3.exception.NumberIsTooLargeException: must have n >= k for binomial coefficient (n, k), got k = {}, n = {}",
            grouped(k), grouped(n)
        )
    } else if n < 0 {
        format!(
            "org.apache.commons.math3.exception.NotPositiveException: must have n >= 0 for binomial coefficient (n, k), got n = {}",
            grouped(n)
        )
    } else if error == commons_math::error::MathError::Overflow {
        "org.apache.commons.math3.exception.MathArithmeticException: arithmetic exception".into()
    } else {
        format!("binomialCoefficient({n}, {k}): {error:?}")
    }
}

pub(crate) fn binomial(n: i32, k: i32) -> Result<i64, String> {
    if let Some(value) = negative_k_result(n, k) {
        return Ok(value);
    }
    commons_math::combinatorics::binomial_coefficient(n, k)
        .map_err(|e| binomial_error(n, k, e))
}

pub(crate) fn approximate_binomial_diagnostic(
    n: i32,
    k: i32,
    ploidy: i32,
    allele_count: i32,
) -> Result<String, String> {
    use rupicard_jdk::java::util::formatter::DoubleFormat;
    let value = match negative_k_result(n, k) {
        Some(v) => v as f64,
        None => commons_math::combinatorics::binomial_coefficient_double(n, k)
            .map_err(|e| binomial_error(n, k, e))?,
    };
    // Formatter rounds the Java decimal representation, including numbers above 2^53.
    let count = DoubleFormat::parse("%.0f")
        .and_then(|fmt| fmt.format(value))
        .map_err(|e| format!("{}: {}", e.class, e.message))?;
    Ok(format!(
        "the number of genotypes is too large for ploidy {ploidy} and {allele_count} alleles: approx. {count}"
    ))
}

pub(crate) fn factorial_log(n: u32) -> Result<f64, String> {
    // The worker accepts only nonnegative Java ints, even though the Rust API takes u32.
    java_int(n)?;
    Ok(commons_math::combinatorics::factorial_log(n))
}

pub(crate) fn log10_e() -> Result<f64, String> {
    // MathUtils.LOG10_E uses Math.log10(Math.E). A reciprocal of rounded ln(10) differs.
    Ok(std::f64::consts::LOG10_E)
}

/// Keep Math.log's reduction identical for scalar and array operations.
#[inline]
pub(crate) fn jdk_log(value: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    return rupicard_jdk::java::lang::math::log_with_reciprocal(value, reciprocal_estimate);
    #[cfg(not(target_arch = "x86_64"))]
    value.ln()
}

pub(crate) fn unary_double(name: &str, value: f64) -> Result<f64, String> {
    use rupicard_jdk::java::lang::math;
    match name {
        "exp" => Ok(commons_math::special::fast_exp_35(value)),
        "log" => Ok(jdk_log(value)),
        "floor" => Ok(math::floor_f64(value)),
        "ceil" => Ok(math::ceil_f64(value)),
        _ => Err("unknown genotype math operation".into()),
    }
}

pub(crate) fn binomial_log(n: i32, k: i32) -> Result<f64, String> {
    if let Some(value) = negative_k_result(n, k) {
        return Ok(if value == 0 { f64::NEG_INFINITY } else { 0.0 });
    }
    commons_math::combinatorics::binomial_coefficient_log(n, k)
        .map_err(|e| binomial_error(n, k, e))
}
