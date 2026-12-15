//! Phred conversions for PairHMM and allele frequency inference.

#[cfg(feature = "jdk-math")]
use crate::pairhmm::jdk_math::JdkMath;

#[cfg(feature = "jdk-math")]
pub(crate) fn qual_to_error_prob_log10(quality: u8) -> f64 {
    -0.1 * f64::from(quality)
}

#[cfg(feature = "jdk-math")]
pub(crate) fn qual_to_prob_log10(quality: u8, math: &JdkMath<'_>) -> f64 {
    math.log10(1.0 - math.pow10(f64::from(quality) / -10.0))
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn qualToErrorProbLog10(env: &mut jni::JNIEnv, qual: f64) -> jni::errors::Result<f64> {
    if qual >= 0.0 {
        return Ok(qual * -0.1);
    }
    let value = env
        .call_static_method(
            "java/lang/Double",
            "toString",
            "(D)Ljava/lang/String;",
            &[qual.into()],
        )?
        .l()?;
    let text: String = env.get_string(&value.into())?.into();
    env.throw_new(
        "java/lang/IllegalArgumentException",
        format!("qual must be >= 0.0 but got {text}"),
    )?;
    Err(jni::errors::Error::JavaException)
}

/// QualityUtils.phredSum(double[]). The scalar overloads deliberately
/// retain MathUtils' scalar behavior for infinities and tied maxima.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn phredSum(env: &mut jni::JNIEnv, phreds: &[f64]) -> jni::errors::Result<f64> {
    use crate::math_utils::{log10SumLog10, log10SumLog10Pair, log10SumLog10Triple};
    match phreds {
        [] => Ok(f64::MAX),
        [one] => Ok(*one),
        [a, b] => Ok(-10.0 * log10SumLog10Pair(env, *a * -0.1, *b * -0.1)?),
        [a, b, c] => Ok(-10.0 * log10SumLog10Triple(env, *a * -0.1, *b * -0.1, *c * -0.1)?),
        _ => {
            let log10Vals: Vec<_> = phreds.iter().map(|&p| p * -0.1).collect();
            Ok(-10.0 * log10SumLog10(env, &log10Vals)?)
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn phredScaleErrorRate(env: &mut jni::JNIEnv, errorRate: f64) -> jni::errors::Result<f64> {
    use crate::natural_log_utils::unary;
    let log10 = unary(env, "log10", errorRate)?;
    if log10.is_nan() || log10 > 0.0 {
        let value = env
            .call_static_method(
                "java/lang/Double",
                "toString",
                "(D)Ljava/lang/String;",
                &[log10.into()],
            )?
            .l()?;
        let text: String = env.get_string(&value.into())?.into();
        env.throw_new(
            "java/lang/IllegalArgumentException",
            format!("errorRateLog10 must be good probability but got {text}"),
        )?;
        return Err(jni::errors::Error::JavaException);
    }
    Ok((-10.0 * log10.max(unary(env, "log10", f64::from_bits(1))?)).abs())
}
