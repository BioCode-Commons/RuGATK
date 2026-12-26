//! Numeric resource attributes used by CreateSomaticPanelOfNormals.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute as Value, VariantContext};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) fn getAttributeAsDoubleList(
    vc: &VariantContext,
    key: &str,
    defaultValue: f64,
) -> HtsResult<Vec<f64>> {
    vc.getCommonInfo().getAttributeAsList(key).into_iter().map(|v| match v {
        Value::Null | Value::Missing => Ok(defaultValue),
        Value::Integer(x) => Ok(f64::from(x)),
        Value::Long(x) => Ok(x as f64),
        Value::Float(x) => Ok(f64::from(x)),
        Value::Double(x) => Ok(x),
        Value::String(s) if s == "." => Ok(defaultValue),
        Value::String(s) => parseDouble(&JStr::from(s.as_str())).map_err(|_| {
            let s = s.trim_matches(|c| c <= ' ');
            exception("java.lang.NumberFormatException", if s.is_empty() {
                "empty String".to_owned()
            } else {
                format!("For input string: \"{s}\"")
            })
        }),
        _ => Err(exception("java.lang.ClassCastException", "Cannot cast resource value to String")),
    }).collect()
}

/// Numeric state for somatic reference confidence. Integer digammas are
/// shared only within one traversal, matching the release's cache bounds.
#[derive(Default)]
pub struct PileupMath {
    digammas:Vec<f64>
}

impl PileupMath {
    fn digamma(&mut self,i:i32)->HtsResult<f64>{
        if i<0 {return Err(exception("java.lang.IllegalArgumentException",format!("Cache doesn't apply to negative number {i}")));}
        if i>=100_000 {return Ok(commons_math::special::digamma(f64::from(i)));}
        let i=i as usize;
        if i>=self.digammas.len(){
            let start=self.digammas.len();
            let end=(start*2).max(i+10);
            self.digammas.extend((start..end).map(|k|if k==0{f64::NEG_INFINITY}else{commons_math::special::digamma(k as f64)}));
        }
        Ok(self.digammas[i])
    }
    pub fn logLikelihoodRatio(&mut self,nRef:i32,altQuals:&[i8],repeatFactor:i32,
        afPrior:Option<&crate::beta_distribution_shape::BetaDistributionShape>)->HtsResult<f64>{
        use crate::{math_utils::fastBernoulliEntropy,natural_log_utils_native::log1mexp,somatic_clustering_model::ln,variant_walker_base_native::internal};
        use commons_math::{combinatorics::binomial_coefficient_log,special::{fast_exp_35,log_gamma}};
        use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
        use rupicard_jdk::java::lang::math::exp_f64;
        use std::sync::OnceLock;

        // Java's byte-quality caches cover 0..=254. Keep the sentinel 255
        // outside the table so a missing quality still raises the same error.
        static QUALITIES:OnceLock<[(f64,f64,f64);255]>=OnceLock::new();
        let cache=QUALITIES.get_or_init(||std::array::from_fn(|i|{
            let q=i as f64;
            let logEpsilon=q*(-std::f64::consts::LN_10/10.);
            (probability_pow10(q / -10.),logEpsilon,log1mexp(logEpsilon,exp_f64))
        }));
        let nAlt=(altQuals.len()as i32).wrapping_mul(repeatFactor);
        let n=nRef.wrapping_add(nAlt);
        let fTildeRatio=fast_exp_35(self.digamma(nRef.wrapping_add(1))?-self.digamma(nAlt.wrapping_add(1))?);
        let mut readSum=0.;
        for &q in altQuals {
            let &(epsilon,logEpsilon,logOneMinusEpsilon)=cache.get(q as u8 as usize)
                .ok_or_else(||exception("java.lang.ArrayIndexOutOfBoundsException","Index 255 out of bounds for length 255"))?;
            let zBarAlt=(1.-epsilon)/(1.-epsilon+epsilon*fTildeRatio);
            readSum+=zBarAlt*(logOneMinusEpsilon-logEpsilon)+fastBernoulliEntropy(zBarAlt);
        }
        let betaEntropy=if let Some(prior)=afPrior {
            let alpha=prior.getAlpha();
            let beta=prior.getBeta();
            log_gamma(alpha+beta)-log_gamma(alpha)-log_gamma(beta)
                -log_gamma(alpha+beta+f64::from(n))+log_gamma(alpha+f64::from(nAlt))+log_gamma(beta+f64::from(nRef))
        }else{
            -ln(f64::from(n.wrapping_add(1))) - binomial_coefficient_log(n,nAlt).map_err(internal)?
        };
        Ok(betaEntropy+readSum*f64::from(repeatFactor))
    }
}
