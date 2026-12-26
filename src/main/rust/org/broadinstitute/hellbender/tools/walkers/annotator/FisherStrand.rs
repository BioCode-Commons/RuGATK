//! Normalization of the strand contingency table before Fisher's exact test.
#![allow(non_snake_case)]

const TARGET_TABLE_SIZE: f64 = 200.0;

/// The first overflowing addition throws, even when a later count would cancel it.
pub fn addExact(first: i32, rest: &[i32]) -> Result<i32, (i32, i32)> {
    rest.iter().try_fold(first, |sum, &count| {
        sum.checked_add(count).ok_or((sum, count))
    })
}

/// Zero keeps the identical array. A negative result requests the original JDK
/// ArithmeticException using the captured counts at the upstream source lines.
pub fn normFactor(counts: [i32; 4]) -> f64 {
    match addExact(counts[0], &counts[1..]) {
        Err(_) => -1.0,
        Ok(sum) if f64::from(sum) <= TARGET_TABLE_SIZE * 2.0 => 0.0,
        Ok(sum) => f64::from(sum) / TARGET_TABLE_SIZE,
    }
}

pub fn normalizeContingencyTable(row: [i32; 2], norm_factor: f64) -> [i32; 2] {
    row.map(|count| (f64::from(count) / norm_factor) as i32)
}

#[cfg(feature = "native-genotypes")]
pub mod native {
    use crate::{failure::{Failure, HtsResult}, math_utils_native::Log10Math};

    pub fn pValueForContingencyTable(table: [i32; 4], math: &Log10Math) -> HtsResult<f64> {
        let factor = super::normFactor(table);
        if factor < 0.0 {
            return Err(Failure(3, "java.lang.ArithmeticException: integer overflow".into()));
        }
        let normalized = if factor == 0.0 {
            table
        } else {
            let [a, b] = super::normalizeContingencyTable([table[0], table[1]], factor);
            let [c, d] = super::normalizeContingencyTable([table[2], table[3]], factor);
            [a, b, c, d]
        };
        crate::fisher_exact_test_native::twoSidedPValue(normalized, math)
    }

    pub fn phredForTable(table: [i32; 4], math: &Log10Math) -> HtsResult<f64> {
        let p = pValueForContingencyTable(table, math)?;
        let log = (math.log10)(if p < 1.0e-320 { 1.0e-320 } else { p });
        if log.is_nan() || log > 0.0 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: errorRateLog10 must be good probability but got {}",
                rupicard_jdk::java::lang::double::toString(log)
            )));
        }
        // The lower bound on p already exceeds Double.MIN_VALUE.
        Ok((-10.0 * log).abs())
    }
}

#[cfg(feature = "htsjdk-jni")]
pub fn pValueForContingencyTable(
    env: &mut jni::JNIEnv,
    counts: [i32; 4],
) -> jni::errors::Result<f64> {
    let factor = normFactor(counts);
    if factor < 0.0 {
        env.throw_new("java/lang/ArithmeticException", "integer overflow")?;
        return Err(jni::errors::Error::JavaException);
    }
    let normalized = if factor == 0.0 {
        counts
    } else {
        let [a, b] = normalizeContingencyTable([counts[0], counts[1]], factor);
        let [c, d] = normalizeContingencyTable([counts[2], counts[3]], factor);
        [a, b, c, d]
    };
    crate::fisher_exact_test::twoSidedPValueForTable(env, normalized)
}

#[cfg(feature = "htsjdk-jni")]
pub fn phredForTable(env: &mut jni::JNIEnv, counts: [i32; 4]) -> jni::errors::Result<f64> {
    let p = pValueForContingencyTable(env, counts)?;
    crate::quality_utils::phredScaleErrorRate(env, if p < 1.0e-320 { 1.0e-320 } else { p })
}
