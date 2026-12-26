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

#[cfg(feature = "htsjdk-jni")]
use crate::{
    cluster_math::ClusterMath, digamma_cache::DigammaCache, math_utils, natural_log_utils,
    quality_utils, reference_types::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{AutoLocal, JClass, JStaticMethodID},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};
#[cfg(feature = "htsjdk-jni")]
struct UnaryMath<'j> {
    class: AutoLocal<'j, JClass<'j>>,
    method: JStaticMethodID,
}
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
pub fn logLikelihoodRatio(
    env: &mut JNIEnv,
    refCount: i32,
    altCount: i32,
    errorProbability: f64,
) -> HtsResult<f64> {
    ConstantErrorModel::new(env, &mut DigammaCache::default(), errorProbability)?
        .logLikelihoodRatio(refCount, altCount)
}

/// A pileup callback runs in its own JNI frame. Keep a strong reference to
/// each defining class for this pass only; never reuse IDs across JVMs.
#[cfg(feature = "htsjdk-jni")]
struct PileupUnary {
    owner: &'static str,
    name: &'static str,
    binding: Option<(jni::objects::GlobalRef, JStaticMethodID)>,
}

#[cfg(feature = "htsjdk-jni")]
impl PileupUnary {
    fn new(owner: &'static str, name: &'static str) -> Self {
        Self {
            owner,
            name,
            binding: None,
        }
    }
    fn apply(&mut self, env: &mut JNIEnv, x: f64) -> HtsResult<f64> {
        if self.binding.is_none() {
            let c = env.find_class(self.owner)?;
            let class = env.auto_local(c);
            let id = env.get_static_method_id(&*class, self.name, "(D)D")?;
            self.binding = Some((env.new_global_ref(&*class)?, id));
        }
        let (owner, id) = self.binding.as_ref().expect("resolved unary method");
        let class: &JClass = owner.as_obj().into();
        // SAFETY: the class owning this static (D)D ID is retained above.
        Ok(unsafe {
            env.call_static_method_unchecked(
                class,
                *id,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }],
            )?
        }
        .d()?)
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) struct PileupMath {
    gamma: PileupUnary,
    exp: PileupUnary,
    log: PileupUnary,
    choose: Option<(jni::objects::GlobalRef, JStaticMethodID)>,
    errorProbabilities: [Option<f64>; 255],
}

#[cfg(feature = "htsjdk-jni")]
impl PileupMath {
    pub(crate) fn new() -> Self {
        Self {
            gamma: PileupUnary::new("org/apache/commons/math3/special/Gamma", "digamma"),
            exp: PileupUnary::new("org/apache/commons/math3/util/FastMath", "exp"),
            log: PileupUnary::new("java/lang/Math", "log"),
            choose: None,
            errorProbabilities: [None; 255],
        }
    }
    fn errorProbability(&mut self, env: &mut JNIEnv, qual: i8) -> jni::errors::Result<f64> {
        let Some(entry) = self.errorProbabilities.get_mut(qual as u8 as usize) else {
            return quality_utils::qualToErrorProbByte(env, qual);
        };
        if let Some(value) = *entry {
            return Ok(value);
        }
        let value = quality_utils::qualToErrorProbByte(env, qual)?;
        *entry = Some(value);
        Ok(value)
    }
    fn logChoose(&mut self, env: &mut JNIEnv, n: i32, k: i32) -> HtsResult<f64> {
        if self.choose.is_none() {
            let c = env.find_class("org/apache/commons/math3/util/CombinatoricsUtils")?;
            let class = env.auto_local(c);
            let id = env.get_static_method_id(&*class, "binomialCoefficientLog", "(II)D")?;
            self.choose = Some((env.new_global_ref(&*class)?, id));
        }
        let (owner, id) = self
            .choose
            .as_ref()
            .expect("resolved binomialCoefficientLog");
        let class: &JClass = owner.as_obj().into();
        // SAFETY: the retained CombinatoricsUtils class owns this static (II)D method.
        Ok(unsafe {
            env.call_static_method_unchecked(
                class,
                *id,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { i: n }, jvalue { i: k }],
            )?
        }
        .d()?)
    }
}

/// Mutect2Engine.logLikelihoodRatio(int, List<Byte>), i.e. one contribution
/// per alternate read and a flat Beta(1,1) prior. Quality order matters.
#[cfg(feature = "htsjdk-jni")]
pub fn logLikelihoodRatioWithQualities(
    env: &mut JNIEnv,
    refCount: i32,
    altQuals: &[i8],
) -> HtsResult<f64> {
    logLikelihoodRatioCached(
        env,
        &mut DigammaCache::default(),
        &mut PileupMath::new(),
        refCount,
        altQuals,
    )
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn logLikelihoodRatioCached(
    env: &mut JNIEnv,
    cache: &mut DigammaCache,
    math: &mut PileupMath,
    nRef: i32,
    altQuals: &[i8],
) -> HtsResult<f64> {
    let nAlt = altQuals.len() as i32;
    let n = nRef.wrapping_add(nAlt);
    let d = cache.getWith(nRef.wrapping_add(1), |i| math.gamma.apply(env, i as f64))?
        - cache.getWith(nAlt.wrapping_add(1), |i| math.gamma.apply(env, i as f64))?;
    let fTildeRatio = math.exp.apply(env, d)?;
    let mut readSum = 0.0;
    for &qual in altQuals {
        let epsilon = match math.errorProbability(env, qual) {
            Ok(value) => value,
            Err(error) if qual != -1 => return Err(error.into()),
            Err(error) => {
                use crate::java_stack_trace::Site;
                let llr = |line| {
                    Site::new(
                        "org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2Engine",
                        "logLikelihoodRatio",
                        "Mutect2Engine.java",
                        line,
                    )
                };
                let quality = Site::new(
                    "org.broadinstitute.hellbender.utils.QualityUtils",
                    "qualToErrorProb",
                    "QualityUtils.java",
                    157,
                );
                let error = quality.propagates(env, error);
                let error = llr(630).propagates(env, error);
                let error = llr(651).propagates(env, error);
                return Err(llr(608).propagates(env, error));
            }
        };
        let zBarAlt = (1.0 - epsilon) / (1.0 - epsilon + epsilon * fTildeRatio);
        let logEpsilon = natural_log_utils::qualToLogErrorProb(env, qual)?;
        let logOneMinusEpsilon = natural_log_utils::qualToLogProb(env, qual)?;
        readSum +=
            zBarAlt * (logOneMinusEpsilon - logEpsilon) + math_utils::fastBernoulliEntropy(zBarAlt);
    }
    let betaEntropy =
        -math.log.apply(env, n.wrapping_add(1) as f64)? - math.logChoose(env, n, nAlt)?;
    Ok(betaEntropy + readSum)
}
