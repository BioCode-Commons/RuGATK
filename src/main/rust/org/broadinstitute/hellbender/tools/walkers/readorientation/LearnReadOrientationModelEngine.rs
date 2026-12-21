//! Read-orientation EM. Filtering also calls the per-observation E step.
#![allow(non_snake_case)]
use crate::{
    artifact_state::ArtifactState::{self, *},
    beta_binomial_distribution::BetaBinomialDistribution,
    beta_distribution_shape::BetaDistributionShape as Shape,
    cluster_math::ClusterMath,
    f1r2_filter_constants::NUM_STATES,
    natural_log_utils::{normalizeFromLogToLinearSpace, normalizeLogWith, unary, LogMethods},
    nucleotide::Nucleotide,
    reference_types::{Failure, HtsResult},
};

fn log_likelihood(math: &mut ClusterMath, shape: &Shape, n: i32, k: i32) -> HtsResult<f64> {
    if n < 0 {
        return Err(Failure(3,"java.lang.IllegalArgumentException: number of trials must be greater than (or equal to) zero.".into()));
    }
    if k < 0 {
        return Err(Failure(3,"java.lang.IllegalArgumentException: Number of successes must be greater than or equal to zero.".into()));
    }
    BetaBinomialDistribution {
        alpha: shape.getAlpha(),
        beta: shape.getBeta(),
        n,
    }
    .logProbability(
        k,
        math,
        |m, n, k| m.log_choose(n, k),
        |m, a, b| m.log_beta(a, b),
    )
}

fn getPseudoCountsForAlleleFraction(state: ArtifactState) -> (f64, f64) {
    match state {
        HOM_REF => (3., 10000.),
        GERMLINE_HET => (5., 5.),
        SOMATIC_HET => (2., 5.),
        HOM_VAR => (10000., 3.),
        _ => (1., 9.),
    }
}
fn getPseudoCountsForAltF1R2Fraction(state: ArtifactState) -> (f64, f64) {
    // The three groups are contiguous in enum order. Avoid scanning them per observation.
    if state.ordinal() < ArtifactState::getF2R1ArtifactStates()[0].ordinal() {
        (100., 1.)
    } else if state.isArtifact() {
        (1., 100.)
    } else {
        (10., 10.)
    }
}
// The two likelihoods depend on the counts and state. Neither depends
// on the current prior. Store them separately so both additions still
// round in exactly the order in computeLogPosterior.
type Terms = [Option<(f64, f64)>; NUM_STATES];
#[derive(Default)]
struct Likelihoods {
    counts: HashMap<(i32, i32, i32), Terms>,
}

#[allow(clippy::too_many_arguments)]
fn computeLogPosterior(
    math: &mut ClusterMath,
    altDepth: i32,
    altF1R2Depth: i32,
    depth: i32,
    statePrior: f64,
    state: ArtifactState,
    methods: Option<&LogMethods>,
    terms: &mut Option<(f64, f64)>,
) -> HtsResult<f64> {
    if !(0.0..=1.0).contains(&statePrior) {
        return Err(Failure(
            3,
            math.format(
                "java.lang.IllegalArgumentException: statePrior must be a probability but got %f",
                &[statePrior],
            )?,
        ));
    }
    let log_prior = match methods {
        Some(m) => m.apply(math.env(), "log", statePrior)?,
        None => unary(math.env(), "log", statePrior)?,
    };
    let (af_term, f1_term) = match *terms {
        Some(pair) => pair,
        None => {
            let (a, b) = getPseudoCountsForAlleleFraction(state);
            let af = Shape::new(a, b)?;
            let (a, b) = getPseudoCountsForAltF1R2Fraction(state);
            let f1 = Shape::new(a, b)?;
            let pair = (
                log_likelihood(math, &af, depth, altDepth)?,
                log_likelihood(math, &f1, altDepth, altF1R2Depth)?,
            );
            *terms = Some(pair);
            pair
        }
    };
    Ok(log_prior + af_term + f1_term)
}
#[allow(clippy::too_many_arguments)]
pub fn computeResponsibilities(
    math: &mut ClusterMath,
    refAllele: Nucleotide,
    altAllele: Nucleotide,
    altDepth: i32,
    f1r2AltCount: i32,
    depth: i32,
    artifactPrior: &[f64; NUM_STATES],
    givenNotHomRef: bool,
) -> HtsResult<[f64; NUM_STATES]> {
    computeResponsibilitiesWith(
        math,
        refAllele,
        altAllele,
        altDepth,
        f1r2AltCount,
        depth,
        artifactPrior,
        givenNotHomRef,
        None,
    )
}
#[allow(clippy::too_many_arguments)]
fn computeResponsibilitiesWith(
    math: &mut ClusterMath,
    refAllele: Nucleotide,
    altAllele: Nucleotide,
    altDepth: i32,
    f1r2AltCount: i32,
    depth: i32,
    artifactPrior: &[f64; NUM_STATES],
    givenNotHomRef: bool,
    training: Option<(&LogMethods, &mut Likelihoods)>,
) -> HtsResult<[f64; NUM_STATES]> {
    // Bound the cache independently of the number of records. Fall back
    // to ordinary evaluation for new count triples after reaching the cap.
    let mut temporary = [None; NUM_STATES];
    let (methods, terms) = match training {
        None => (None, &mut temporary),
        Some((methods, cache)) => {
            let key = (depth, altDepth, f1r2AltCount);
            let terms = if cache.counts.len() < 8192 {
                cache.counts.entry(key).or_insert([None; NUM_STATES])
            } else {
                cache.counts.get_mut(&key).unwrap_or(&mut temporary)
            };
            (Some(methods), terms)
        }
    };
    let mut log = [f64::NEG_INFINITY; NUM_STATES];
    let refToRefArtifacts = ArtifactState::getRefToRefArtifacts(refAllele)?;
    for state in ArtifactState::getStates() {
        if refToRefArtifacts.contains(&state)
            || (state.isArtifact() && state.getAltAlleleOfArtifact() != altAllele)
        {
            continue;
        }
        let i = state.ordinal();
        log[i] = computeLogPosterior(
            math,
            altDepth,
            f1r2AltCount,
            depth,
            artifactPrior[i],
            state,
            methods,
            &mut terms[i],
        )?;
    }
    if givenNotHomRef {
        log[HOM_REF.ordinal()] = f64::NEG_INFINITY;
    }
    if let Some(m) = methods {
        normalizeLogWith(&mut log, false, |name, x| m.apply(math.env(), name, x))?;
    } else {
        normalizeFromLogToLinearSpace(math.env(), &mut log)?;
    }
    Ok(log)
}

use crate::{
    alt_site_record::AltSiteRecord,
    artifact_prior::ArtifactPrior,
    cluster_math::ebe_add,
    contamination_math::{doubles, read_doubles},
    f1r2_filter_constants::{isCanonical, REFERENCE_CONTEXT_SIZE},
    f1r2_filter_utils::{getMiddleBase, labelToTriplet, HistogramBins},
    instance_method::invoke,
    math_utils::{normalizeSumToOne, sumArrayFunction},
    read_orientation::ReadOrientation,
    reference_types::text,
};
use jni::{
    objects::{AutoLocal, JClass, JDoubleArray, JObject, JStaticMethodID},
    JNIEnv,
};
use std::collections::HashMap;

type States = [f64; NUM_STATES];
type Key = (i32, Nucleotide, ReadOrientation);
const MATRIX: &str = "org/apache/commons/math3/linear/Array2DRowRealMatrix";
const VECTOR: &str = "org/apache/commons/math3/linear/ArrayRealVector";

pub fn getFlatPrior(refAllele: Nucleotide) -> HtsResult<States> {
    let excluded = ArtifactState::getRefToRefArtifacts(refAllele)?;
    let mut prior = [1.0 / (NUM_STATES - excluded.len()) as f64; NUM_STATES];
    for state in excluded {
        ArtifactState::setStatePrior(&mut prior, 0.0, state);
    }
    Ok(prior)
}

fn createKey(depth: i32, alt: Nucleotide, orientation: ReadOrientation) -> Key {
    (depth, alt, orientation)
}

/// Bound on first use within one M-step. No lookups or array copies
/// intervene between getRow and scale on subsequent reference bins.
#[derive(Default)]
struct HistogramScale<'j> {
    binding: Option<(AutoLocal<'j, JClass<'j>>, JStaticMethodID)>,
}
impl<'j> HistogramScale<'j> {
    fn scale(
        &mut self,
        env: &mut JNIEnv<'j>,
        count: f64,
        values: &JDoubleArray,
    ) -> HtsResult<Vec<f64>> {
        let (class, method) = match &self.binding {
            Some(binding) => binding,
            None => {
                let arrays = env.find_class("org/apache/commons/math3/util/MathArrays")?;
                let class = env.auto_local(arrays);
                let method = env.get_static_method_id(&*class, "scale", "(D[D)[D")?;
                self.binding.insert((class, method))
            }
        };
        // SAFETY: keep the declaring class live next to its ID. Both callers
        // pass a Java double[] from getRow or a newly populated double[].
        let array = unsafe {
            env.call_static_method_unchecked(
                &**class,
                *method,
                jni::signature::ReturnType::Array,
                &[
                    jni::sys::jvalue { d: count },
                    jni::sys::jvalue { l: values.as_raw() },
                ],
            )?
        }
        .l()?;
        let result = env.auto_local(JDoubleArray::from(array));
        let mut row = vec![0.; NUM_STATES];
        env.get_double_array_region(&*result, 0, &mut row)?;
        Ok(row)
    }
}
fn matrixRow<'j>(
    env: &mut JNIEnv<'j>,
    matrix: &JObject,
    index: i32,
) -> HtsResult<AutoLocal<'j, JDoubleArray<'j>>> {
    let array = invoke!(env, matrix, "getRow", "(I)[D", &[index.into()])?.l()?;
    Ok(env.auto_local(JDoubleArray::from(array)))
}

fn row(env: &mut JNIEnv, matrix: &JObject, index: i32) -> HtsResult<Vec<f64>> {
    let array = matrixRow(env, matrix, index)?;
    let mut result = vec![0.0; NUM_STATES];
    env.get_double_array_region(&*array, 0, &mut result)?;
    Ok(result)
}
fn setRow(env: &mut JNIEnv, matrix: &JObject, index: i32, values: &States) -> HtsResult<()> {
    let values = env.auto_local(doubles(env, values)?);
    invoke!(
        env,
        matrix,
        "setRow",
        "(I[D)V",
        &[index.into(), (&*values).into()]
    )?;
    Ok(())
}
fn arrayAdd(env: &mut JNIEnv, left: &[f64], right: &[f64]) -> HtsResult<Vec<f64>> {
    env.with_local_frame(8, |env| {
        let left = doubles(env, left)?;
        let right = doubles(env, right)?;
        let result = ebe_add(env, &left, &right)?;
        read_doubles(env, result.into())
    })
}
fn vector<'j>(env: &mut JNIEnv<'j>, values: &[f64]) -> HtsResult<AutoLocal<'j, JObject<'j>>> {
    let array = env.auto_local(doubles(env, values)?);
    let v = env.new_object(VECTOR, "([D)V", &[(&*array).into()])?;
    Ok(env.auto_local(v))
}
fn toArray(env: &mut JNIEnv, v: &JObject) -> HtsResult<Vec<f64>> {
    env.with_local_frame(4, |env| {
        let result = invoke!(env, v, "toArray", "()[D", &[])?.l()?;
        read_doubles(env, result)
    })
}
fn sumValues(env: &mut JNIEnv, h: &JObject) -> HtsResult<i32> {
    Ok(invoke!(env, h, "getSumOfValues", "()D", &[])?.d()? as i32)
}

pub struct LearnReadOrientationModelEngine<'a, 'j> {
    convergenceThreshold: f64,
    maxEMIterations: i32,
    referenceContext: String,
    refAllele: Nucleotide,
    refHistogram: &'a JObject<'a>,
    altDepthOneHistograms: &'a [JObject<'a>],
    altDesignMatrix: &'a [AltSiteRecord],
    altResponsibilities: AutoLocal<'j, JObject<'j>>,
    responsibilitiesOfAltDepth1Sites: HashMap<Key, States>,
    refResponsibilities: AutoLocal<'j, JObject<'j>>,
    numAltExamples: i32,
    numRefExamples: i32,
    numExamples: i32,
    effectiveCounts: AutoLocal<'j, JObject<'j>>,
    numIterations: i32,
    maxDepth: i32,
}
impl<'a, 'j> LearnReadOrientationModelEngine<'a, 'j> {
    pub fn new(
        env: &mut JNIEnv<'j>,
        refHistogram: &'a JObject<'a>,
        altDepthOneHistograms: &'a [JObject<'a>],
        altDesignMatrix: &'a [AltSiteRecord],
        convergenceThreshold: f64,
        maxEMIterations: i32,
        maxDepth: i32,
    ) -> HtsResult<Self> {
        let effectiveCounts = env.new_object(VECTOR, "(I)V", &[(NUM_STATES as i32).into()])?;
        let effectiveCounts = env.auto_local(effectiveCounts);
        if refHistogram.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        let referenceContext = text(env, refHistogram, "getValueLabel")?;
        if referenceContext.encode_utf16().count() != REFERENCE_CONTEXT_SIZE {
            return Err(Failure(3,format!("java.lang.IllegalStateException: reference context must have length {REFERENCE_CONTEXT_SIZE} but got {referenceContext}")));
        }
        if !isCanonical(env, &referenceContext)? {
            return Err(Failure(3,format!("java.lang.IllegalStateException: {referenceContext} is not in the set of canonical kmers")));
        }
        let mut numAltExamples = altDesignMatrix.len() as i32;
        for h in altDepthOneHistograms {
            numAltExamples = numAltExamples.wrapping_add(sumValues(env, h)?);
        }
        let numRefExamples = sumValues(env, refHistogram)?;
        let numExamples = numRefExamples.wrapping_add(numAltExamples);
        // Keep the actual library constructors, including their dimension checks.
        use crate::java_stack_trace::{AtJavaSite, Site};
        let mut matrix = |rows: i32, line| -> HtsResult<_> {
            const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.readorientation.LearnReadOrientationModelEngine";
            let constructor = Site::new(
                OWNER,
                "<init>",
                "LearnReadOrientationModelEngine.java",
                line,
            );
            let m = env
                .new_object(MATRIX, "(II)V", &[rows.into(), (NUM_STATES as i32).into()])
                .at_pending(env, constructor)?;
            Ok(env.auto_local(m))
        };
        let refResponsibilities = matrix(maxDepth, 129)?;
        let altResponsibilities = matrix(altDesignMatrix.len() as i32, 131)?;
        let refAllele = getMiddleBase(env, &referenceContext)?;
        Ok(Self {
            convergenceThreshold,
            maxEMIterations,
            referenceContext,
            refAllele,
            refHistogram,
            altDepthOneHistograms,
            altDesignMatrix,
            altResponsibilities,
            responsibilitiesOfAltDepth1Sites: HashMap::new(),
            refResponsibilities,
            numAltExamples,
            numRefExamples,
            numExamples,
            effectiveCounts,
            numIterations: 0,
            maxDepth,
        })
    }
    pub fn learnPriorForArtifactStates(
        &mut self,
        math: &mut ClusterMath<'_, 'j>,
        mut info: impl FnMut(&str),
    ) -> HtsResult<ArtifactPrior> {
        let pseudocounts = getFlatPrior(self.refAllele)?;
        let mut statePrior = pseudocounts;
        let methods = LogMethods::new(math.env())?;
        let mut likelihoods = Likelihoods::default();
        loop {
            let oldStatePrior = statePrior;
            self.takeEstep(math, &statePrior, &methods, &mut likelihoods)?;
            statePrior = self.takeMstep(math, &pseudocounts)?;
            let distance = math.env().with_local_frame(8, |env| -> HtsResult<f64> {
                let a = doubles(env, &oldStatePrior)?;
                let b = doubles(env, &statePrior)?;
                Ok(env
                    .call_static_method(
                        "org/apache/commons/math3/util/MathArrays",
                        "distance",
                        "([D[D)D",
                        &[(&a).into(), (&b).into()],
                    )?
                    .d()?)
            })?;
            self.numIterations = self.numIterations.wrapping_add(1);
            if !(distance > self.convergenceThreshold && self.numIterations < self.maxEMIterations)
            {
                break;
            }
        }
        let pattern = if self.numIterations == self.maxEMIterations {
            "Context %s: with %s ref and %s alt examples, EM failed to converge within %d steps"
        } else {
            "Context %s: with %s ref and %s alt examples, EM converged in %d steps"
        };
        let message = math.env().with_local_frame(12, |env| {
            let context = env.new_string(&self.referenceContext)?;
            let mut integer = |v: i32| {
                env.call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[v.into()],
                )?
                .l()
            };
            let nr = integer(self.numRefExamples)?;
            let na = integer(self.numAltExamples)?;
            let count = integer(self.numIterations)?;
            crate::logging_utils::format(env, pattern, &[&context, &nr, &na, &count])
        })?;
        info(&message);
        Ok(ArtifactPrior::new(
            self.referenceContext.clone(),
            statePrior,
            self.numExamples,
            self.numAltExamples,
        ))
    }
    fn takeEstep(
        &mut self,
        math: &mut ClusterMath,
        prior: &States,
        methods: &LogMethods,
        likelihoods: &mut Likelihoods,
    ) -> HtsResult<()> {
        let r = self.refAllele;
        for i in 0..self.maxDepth {
            let values = computeResponsibilitiesWith(
                math,
                r,
                r,
                0,
                0,
                i + 1,
                prior,
                false,
                Some((methods, likelihoods)),
            )?;
            setRow(math.env(), &self.refResponsibilities, i, &values)?;
        }
        for (i, record) in self.altDesignMatrix.iter().enumerate() {
            let values = computeResponsibilitiesWith(
                math,
                r,
                record.getAltAllele(),
                record.getAltCount(),
                record.getAltF1R2(),
                record.getDepth(),
                prior,
                false,
                Some((methods, likelihoods)),
            )?;
            setRow(math.env(), &self.altResponsibilities, i as i32, &values)?;
        }
        for depth in 1..=self.maxDepth {
            for alt in Nucleotide::STANDARD_BASES {
                if alt == r {
                    continue;
                }
                for orientation in ReadOrientation::values() {
                    let f1 = i32::from(orientation == ReadOrientation::F1R2);
                    let values = computeResponsibilitiesWith(
                        math,
                        r,
                        alt,
                        1,
                        f1,
                        depth,
                        prior,
                        false,
                        Some((methods, likelihoods)),
                    )?;
                    self.responsibilitiesOfAltDepth1Sites
                        .insert(createKey(depth, alt, orientation), values);
                }
            }
        }
        Ok(())
    }
    fn takeMstep(
        &mut self,
        math: &mut ClusterMath<'_, 'j>,
        pseudocounts: &States,
    ) -> HtsResult<States> {
        let design = sumArrayFunction(0, self.altDesignMatrix.len() as i32, |i| {
            self.getAltResonsibilities(math.env(), i)
        })?;
        let mut bins = HistogramBins::default();
        let mut scale = HistogramScale::default();
        let mut histograms = vec![0.; NUM_STATES];
        // Accumulate in input order. The key map above is lookup-only.
        for h in self.altDepthOneHistograms {
            let label = text(math.env(), h, "getValueLabel")?;
            let (_, alt, orientation) = labelToTriplet(math.env(), &label)?;
            let hist = sumArrayFunction(0, self.maxDepth, |i| {
                let count = bins.binValue(math.env(), h, i + 1)?;
                let key = createKey(i + 1, alt, orientation);
                let values = self
                    .responsibilitiesOfAltDepth1Sites
                    .get(&key)
                    .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                let env = math.env();
                let array = env.auto_local(doubles(env, values)?);
                scale.scale(env, count, &array)
            })?;
            histograms = arrayAdd(math.env(), &histograms, &hist)?;
        }
        let alt = arrayAdd(math.env(), &design, &histograms)?;
        let reference = sumArrayFunction(0, self.maxDepth, |i| {
            let count = bins.binValue(math.env(), self.refHistogram, i + 1)?;
            let env = math.env();
            let values = matrixRow(env, &self.refResponsibilities, i)?;
            scale.scale(env, count, &values)
        })?;
        let counts = arrayAdd(math.env(), &alt, &reference)?;
        let env = math.env();
        self.effectiveCounts = vector(env, &counts)?;
        let flat = vector(env, pseudocounts)?;
        let result=invoke!(env,&*self.effectiveCounts,"add","(Lorg/apache/commons/math3/linear/RealVector;)Lorg/apache/commons/math3/linear/RealVector;",&[(&*flat).into()])?.l()?;
        let result = env.auto_local(result);
        let total = toArray(env, &result)?;
        normalizeSumToOne(env, &total)?
            .try_into()
            .map_err(|_| Failure(3, "unexpected artifact state count".into()))
    }
    pub fn getEffectiveCounts(&self, env: &mut JNIEnv) -> HtsResult<Vec<f64>> {
        toArray(env, &self.effectiveCounts)
    }
    pub fn getRefResonsibilities(&self, env: &mut JNIEnv, index: i32) -> HtsResult<Vec<f64>> {
        row(env, &self.refResponsibilities, index)
    }
    pub fn getAltResonsibilities(&self, env: &mut JNIEnv, index: i32) -> HtsResult<Vec<f64>> {
        row(env, &self.altResponsibilities, index)
    }
}
