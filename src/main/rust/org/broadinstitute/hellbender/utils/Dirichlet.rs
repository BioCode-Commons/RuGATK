//! Arithmetic inside the five Dirichlet weight transformations.
//! Commons Math digamma and JDK Math.exp/log10 run at their original call sites.
#![allow(non_snake_case)]

/// meanWeights and the ratio passed by log10MeanWeights to Math.log10.
pub fn meanWeights(alpha: f64, sum: f64) -> f64 {
    alpha / sum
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
    pub fn new(env: &mut jni::JNIEnv, alpha: &[f64]) -> jni::errors::Result<Self> {
        let message = if alpha.is_empty() {
            "Dirichlet parameters must have at least one element"
        } else if !alpha.iter().all(|&a| a >= 0.0) {
            "Dirichlet parameters may not be negative"
        } else if !alpha.iter().all(|a| a.is_finite()) {
            "Dirichlet parameters must be finite"
        } else {
            return Ok(Self {
                alpha: alpha.to_vec(),
            });
        };
        env.throw_new("java/lang/IllegalArgumentException", message)?;
        Err(jni::errors::Error::JavaException)
    }
    pub fn log10MeanWeights(&self, env: &mut jni::JNIEnv) -> jni::errors::Result<Vec<f64>> {
        let sum = crate::math_utils::sum(&self.alpha);
        self.alpha
            .iter()
            .map(|&x| crate::natural_log_utils::unary(env, "log10", meanWeights(x, sum)))
            .collect()
    }
    pub fn size(&self) -> usize {
        self.alpha.len()
    }
}
