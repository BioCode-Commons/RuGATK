//! GATK's beta-binomial arithmetic. The caller supplies the release Commons Math methods.
#![allow(non_snake_case)]

pub struct BetaBinomialDistribution {
    pub alpha: f64,
    pub beta: f64,
    pub n: i32,
}

impl BetaBinomialDistribution {
    /// The public entry validates k before dispatching here, as in GATK.
    pub fn logProbability<C, E>(
        &self,
        k: i32,
        context: &mut C,
        log_choose: impl FnOnce(&mut C, i32, i32) -> Result<f64, E>,
        mut log_beta: impl FnMut(&mut C, f64, f64) -> Result<f64, E>,
    ) -> Result<f64, E> {
        if !Self::in_support(k, self.n) {
            return Ok(f64::NEG_INFINITY);
        }
        let coefficient = log_choose(context, self.n, k)?;
        let posterior = log_beta(context, Self::alpha_at(k, self.alpha), Self::beta_at(self.n, k, self.beta))?;
        Ok(Self::from_log_terms(coefficient, posterior, log_beta(context, self.alpha, self.beta)?))
    }

    // Both the Rust entry and the JVM binding use these operations. The JVM
    // can then invoke the three release Commons Math functions directly.
    pub fn in_support(k: i32, n: i32) -> bool {
        k <= n
    }

    pub fn alpha_at(k: i32, alpha: f64) -> f64 {
        f64::from(k) + alpha
    }

    pub fn beta_at(n: i32, k: i32, beta: f64) -> f64 {
        f64::from(n.wrapping_sub(k)) + beta
    }

    pub fn from_log_terms(coefficient: f64, posterior: f64, prior: f64) -> f64 {
        coefficient + posterior - prior
    }

    /// Invoke the original virtual probability method, including subclass overrides.
    pub fn cumulativeProbability<E>(
        k: i32, mut probability: impl FnMut(i32) -> Result<f64, E>,
    ) -> Result<f64, E> {
        let mut sum = 0.0;
        let mut i: i32 = 0;
        while i <= k {
            sum += probability(i)?;
            i = i.wrapping_add(1);
        }
        Ok(sum)
    }

    pub fn getNumericalMean(&self) -> f64 {
        (f64::from(self.n) * self.alpha) / (self.alpha + self.beta)
    }

    pub fn getNumericalVariance(&self) -> f64 {
        let total = self.alpha + self.beta;
        (f64::from(self.n) * self.alpha * self.beta) * (total + f64::from(self.n))
            / (total * total * (total + 1.0))
    }
}
