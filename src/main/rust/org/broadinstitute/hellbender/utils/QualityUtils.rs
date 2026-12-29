//! Phred conversions for PairHMM and allele frequency inference.

pub(crate) fn qual_to_error_prob_log10(quality: u8) -> f64 {
    -0.1 * f64::from(quality)
}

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

/// QualityUtils.errorProbToQual(double) for an in-process assembly.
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

pub const MAPPING_QUALITY_UNAVAILABLE: i32 = 255;

pub const MIN_USABLE_Q_SCORE: i8 = 6;

/// Same division as QualityUtils.qualToErrorProb(double). Do not substitute
/// the -0.1 multiplication from the log10 variant.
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
