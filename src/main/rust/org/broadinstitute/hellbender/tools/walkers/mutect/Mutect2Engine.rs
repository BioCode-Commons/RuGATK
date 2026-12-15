//! Shared standard read filters in Mutect2Engine order.
#![allow(non_snake_case)]
pub(crate) fn makeStandardMutect2ReadFilters() -> &'static [&'static str] {
    &[
        "MappingQualityReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappingQualityNotZeroReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "NonChimericOriginalAlignmentReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "ReadLengthReadFilter",
        "GoodCigarReadFilter",
        "WellformedReadFilter",
    ]
}

pub(crate) const READ_QUALITY_FILTER_THRESHOLD: i32 = 20;
pub(crate) const MIN_READ_LENGTH: i32 = 30;

use crate::{
    cluster_math::ClusterMath, digamma_cache::DigammaCache, math_utils, natural_log_utils,
    quality_utils, reference_types::HtsResult,
};
use jni::{
    objects::{AutoLocal, JClass, JStaticMethodID},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};
struct UnaryMath<'j> {
    class: AutoLocal<'j, JClass<'j>>,
    method: JStaticMethodID,
}
impl<'j> UnaryMath<'j> {
    fn resolve(env: &mut JNIEnv<'j>, owner: &str, name: &str) -> HtsResult<Self> {
        let c = env.find_class(owner)?;
        let class = env.auto_local(c);
        let method = env.get_static_method_id(&*class, name, "(D)D")?;
        Ok(Self { class, method })
    }
    fn apply(&self, env: &mut JNIEnv, x: f64) -> HtsResult<f64> {
        // SAFETY: resolve binds this static (D)D method on the retained class.
        let result = unsafe {
            env.call_static_method_unchecked(
                &*self.class,
                self.method,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }],
            )?
        };
        Ok(result.d()?)
    }
}
/// Flat Beta(1,1) prior and the repeated, constant error probability overload.
pub struct ConstantErrorModel<'a, 'j> {
    math: ClusterMath<'a, 'j>,
    cache: &'a mut DigammaCache,
    exp: UnaryMath<'j>,
    log: UnaryMath<'j>,
    // A pair of support counts is sufficient only within this fixed-error pass.
    // Reusing the result never changes the ordering of the chain queue.
    byCount: std::collections::HashMap<(i32, i32), f64>,
    epsilon: f64,
    logEpsilon: f64,
    logOneMinusEpsilon: f64,
}
impl<'a, 'j> ConstantErrorModel<'a, 'j> {
    pub fn new(
        env: &'a mut JNIEnv<'j>,
        cache: &'a mut DigammaCache,
        errorProbability: f64,
    ) -> HtsResult<Self> {
        let q = quality_utils::errorProbToQual(env, errorProbability)?;
        Ok(Self {
            cache,
            byCount: std::collections::HashMap::new(),
            exp: UnaryMath::resolve(env, "org/apache/commons/math3/util/FastMath", "exp")?,
            log: UnaryMath::resolve(env, "java/lang/Math", "log")?,
            epsilon: quality_utils::qualToErrorProb(env, q as f64)?,
            logEpsilon: natural_log_utils::qualToLogErrorProb(env, q)?,
            logOneMinusEpsilon: natural_log_utils::qualToLogProb(env, q)?,
            math: ClusterMath::new(env)?,
        })
    }
    pub fn logLikelihoodRatio(&mut self, nRef: i32, nAlt: i32) -> HtsResult<f64> {
        if let Some(&v) = self.byCount.get(&(nRef, nAlt)) {
            return Ok(v);
        }
        let n = nRef.wrapping_add(nAlt);
        let d = math_utils::digamma(self.cache, &mut self.math, nRef.wrapping_add(1))?
            - math_utils::digamma(self.cache, &mut self.math, nAlt.wrapping_add(1))?;
        let fTildeRatio = self.exp.apply(self.math.env(), d)?;
        let zBarAlt = (1.0 - self.epsilon) / (1.0 - self.epsilon + self.epsilon * fTildeRatio);
        let readSum = 0.0
            + (zBarAlt * (self.logOneMinusEpsilon - self.logEpsilon)
                + math_utils::fastBernoulliEntropy(zBarAlt));
        let betaEntropy = -self.log.apply(self.math.env(), n.wrapping_add(1) as f64)?
            - self.math.log_choose(n, nAlt)?;
        let result = betaEntropy + readSum * nAlt as f64;
        self.byCount.insert((nRef, nAlt), result);
        Ok(result)
    }
}
pub fn logLikelihoodRatio(
    env: &mut JNIEnv,
    refCount: i32,
    altCount: i32,
    errorProbability: f64,
) -> HtsResult<f64> {
    ConstantErrorModel::new(env, &mut DigammaCache::default(), errorProbability)?
        .logLikelihoodRatio(refCount, altCount)
}
