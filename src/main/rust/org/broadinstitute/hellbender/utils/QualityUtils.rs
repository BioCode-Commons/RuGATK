//! Phred conversions for PairHMM and allele frequency inference.

#[cfg(feature = "jdk-math")]
use crate::pairhmm::jdk_math::JdkMath;

#[cfg(any(feature = "jdk-math", feature = "jvm-free"))]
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

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub fn phredSum(phreds: &[f64]) -> crate::failure::HtsResult<f64> {
    let math = crate::genotype_gvcfs_native::genotypingMath();
    match phreds {
        [] => Ok(f64::MAX),
        [one] => Ok(*one),
        [a, b] => Ok(-10.0 * math.log10SumLog10Pair(*a * -0.1, *b * -0.1)),
        [a, b, c] => Ok(-10.0 * math.log10SumLog10Triple(*a * -0.1, *b * -0.1, *c * -0.1)),
        _ => {
            let values: Vec<_> = phreds.iter().map(|&v| v * -0.1).collect();
            Ok(-10.0 * math.log10SumLog10(&values)?)
        }
    }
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

/// QualityUtils.qualToErrorProb(double) uses division, not multiplication
/// by the rounded reciprocal of -10.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn qualToErrorProb(env: &mut jni::JNIEnv, qual: f64) -> jni::errors::Result<f64> {
    if qual.is_nan() || qual < 0.0 {
        return qualToErrorProbLog10(env, qual);
    }
    crate::math_utils::pow10(env, qual / -10.0)
}

/// QualityUtils.errorProbToQual(double) for an in-process assembly.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[allow(non_snake_case)]
pub fn errorProbToQual(errorRate: f64) -> crate::failure::HtsResult<i8> {
    use rupicard_jdk::java::lang::{double::toString, math::round_f64};
    if !(0.0..=1.0).contains(&errorRate) {
        return Err(crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException",
            format!("errorRate must be good probability but got {}", toString(errorRate)),
        ));
    }
    // The original narrows the rounded long through double. In particular
    // log10(0) produces a saturated high quality instead of a wrapped int.
    const MAX_SAM_QUAL_SCORE: i32 = 93;
    if errorRate == 0.0 {
        return Ok(MAX_SAM_QUAL_SCORE as i8);
    }
    let d = round_f64(-10.0 * crate::qual_quantizer::log10(errorRate)) as f64;
    Ok((d as i32).clamp(1, MAX_SAM_QUAL_SCORE) as i8)
}

/// QualityUtils.errorProbToQual(double), with the pinned SAMUtils.MAX_PHRED_SCORE.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn errorProbToQual(env: &mut jni::JNIEnv, errorRate: f64) -> jni::errors::Result<i8> {
    const MAX_SAM_QUAL_SCORE: i32 = 93;
    if !(0.0..=1.0).contains(&errorRate) {
        let value = env
            .call_static_method(
                "java/lang/Double",
                "toString",
                "(D)Ljava/lang/String;",
                &[errorRate.into()],
            )?
            .l()?;
        let text: String = env.get_string(&value.into())?.into();
        env.throw_new(
            "java/lang/IllegalArgumentException",
            format!("errorRate must be good probability but got {text}"),
        )?;
        return Err(jni::errors::Error::JavaException);
    }
    let scaled = -10.0 * crate::natural_log_utils::unary(env, "log10", errorRate)?;
    // Upstream converts Math.round's long through double before narrowing
    // to int. In particular a zero probability saturates at the upper bound.
    let d = env
        .call_static_method("java/lang/Math", "round", "(D)J", &[scaled.into()])?
        .j()? as f64;
    Ok((d as i32).clamp(1, MAX_SAM_QUAL_SCORE) as i8)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn qualToProb(env: &mut jni::JNIEnv, qual: f64) -> jni::errors::Result<f64> {
    Ok(1.0 - qualToErrorProb(env, qual)?)
}

pub const MAPPING_QUALITY_UNAVAILABLE: i32 = 255;

pub const MIN_USABLE_Q_SCORE: i8 = 6;

/// The byte overload addresses a 255-entry table as an unsigned quality.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn qualToErrorProbByte(env: &mut jni::JNIEnv, qual: i8) -> jni::errors::Result<f64> {
    if qual as u8 == 255 {
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            "Index 255 out of bounds for length 255",
        )?;
        return Err(jni::errors::Error::JavaException);
    }
    qualToErrorProb(env, qual as u8 as f64)
}

/// Same division as QualityUtils.qualToErrorProb(double). Do not substitute
/// the -0.1 multiplication from the log10 variant.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[allow(non_snake_case)]
pub fn qualToProb(qual: f64, pow10: fn(f64) -> f64) -> crate::failure::HtsResult<f64> {
    if qual >= 0.0 {
        return Ok(1.0 - pow10(qual / -10.0));
    }
    Err(crate::failure::Failure(
        3,
        format!(
            "java.lang.IllegalArgumentException: qual must be >= 0.0 but got {}",
            rupicard_jdk::java::lang::double::toString(qual)
        ),
    ))
}
