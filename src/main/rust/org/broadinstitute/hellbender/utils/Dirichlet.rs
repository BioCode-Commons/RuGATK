//! Arithmetic inside the five Dirichlet weight transformations.
//! Validate all parameters before summing or transforming any weight.
#![allow(non_snake_case)]

/// meanWeights and the ratio passed by log10MeanWeights to Math.log10.
pub fn meanWeights(alpha: f64, sum: f64) -> f64 {
    alpha / sum
}

#[cfg(feature = "native-genotypes")]
fn validate(alpha: &[f64]) -> Result<(), &'static str> {
    if alpha.is_empty() {
        Err("Dirichlet parameters must have at least one element")
    } else if !alpha.iter().all(|&x| x >= 0.0) {
        Err("Dirichlet parameters may not be negative")
    } else if !alpha.iter().all(|x| x.is_finite()) {
        Err("Dirichlet parameters must be finite")
    } else {
        Ok(())
    }
}

#[cfg(feature = "native-genotypes")]
fn applyLog10MeanWeights(alpha: &mut [f64], log10: fn(f64) -> f64) {
    let sum = alpha.iter().fold(0.0, |a, b| a + b);
    for value in alpha {
        *value = log10(meanWeights(*value, sum));
    }
}

#[cfg(feature = "native-genotypes")]
pub fn log10MeanWeights(alpha: &mut [f64], log10: fn(f64) -> f64) -> crate::failure::HtsResult<()> {
    validate(alpha).map_err(|message| {
        crate::failure::Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
    })?;
    applyLog10MeanWeights(alpha, log10);
    Ok(())
}

/// effectiveLogMultinomialWeights and the exponent used by effectiveMultinomialWeights.
pub fn effectiveLogMultinomialWeights(digamma_alpha: f64, digamma_sum: f64) -> f64 {
    digamma_alpha - digamma_sum
}

pub fn effectiveLog10MultinomialWeights(digamma_alpha: f64, digamma_sum: f64, log10_e: f64) -> f64 {
    effectiveLogMultinomialWeights(digamma_alpha, digamma_sum) * log10_e
}

#[cfg(feature = "htsjdk-jni")]
pub struct Dirichlet {
    alpha: Vec<f64>,
}
#[cfg(feature = "htsjdk-jni")]
impl Dirichlet {
    fn validateParameters(env: &mut jni::JNIEnv, alpha: &[f64]) -> jni::errors::Result<()> {
        if let Err(message) = validate(alpha) {
            env.throw_new("java/lang/IllegalArgumentException", message)?;
            return Err(jni::errors::Error::JavaException);
        }
        Ok(())
    }
    pub fn new(env: &mut jni::JNIEnv, alpha: &[f64]) -> jni::errors::Result<Self> {
        Self::validateParameters(env, alpha)?;
        Ok(Self { alpha: alpha.to_vec() })
    }
    #[cfg(target_arch = "x86_64")]
    fn transform(_env: &mut jni::JNIEnv, alpha: &mut [f64]) -> jni::errors::Result<()> {
        applyLog10MeanWeights(alpha, crate::math_utils::jdkLog10);
        Ok(())
    }
    #[cfg(not(target_arch = "x86_64"))]
    fn transform(env: &mut jni::JNIEnv, alpha: &mut [f64]) -> jni::errors::Result<()> {
        let sum = crate::math_utils::sum(alpha);
        for x in alpha {
            *x = crate::natural_log_utils::unary(env, "log10", meanWeights(*x, sum))?;
        }
        Ok(())
    }
    pub(crate) fn log10MeanWeightsInPlace(
        env: &mut jni::JNIEnv,
        alpha: &mut [f64],
    ) -> jni::errors::Result<()> {
        Self::validateParameters(env, alpha)?;
        Self::transform(env, alpha)
    }
    pub fn log10MeanWeights(&self, env: &mut jni::JNIEnv) -> jni::errors::Result<Vec<f64>> {
        let mut weights = self.alpha.clone();
        Self::transform(env, &mut weights)?;
        Ok(weights)
    }
    pub fn size(&self) -> usize {
        self.alpha.len()
    }
}
