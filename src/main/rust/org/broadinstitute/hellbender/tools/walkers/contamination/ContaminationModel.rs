//! GATK 4.7.0.0 contamination estimation from genotyped homozygous loci.
#![allow(non_snake_case)]
use crate::{
    contamination_math::{self as api, BINDINGS},
    contamination_segmenter, math_utils,
    minor_allele_fraction_record::MinorAlleleFractionRecord,
    optimization_utils,
    pileup_summary::PileupSummary,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::JNIEnv;
use std::{cell::RefCell, rc::Rc};

const INITIAL_MAF_THRESHOLD: f64 = 0.40;
const MAF_STEP_SIZE: f64 = 0.04;
const PRECISION_FOR_STANDARD_ERROR: f64 = 0.000001;
const INITIAL_GUESSES: [f64; 4] = [0.02, 0.05, 0.1, 0.2];

pub(crate) struct ContaminationModel {
    contamination: f64,
    errorRate: f64,
    minorAlleleFractions: Vec<f64>,
    segments: Vec<Vec<usize>>,
    sites: Rc<Vec<PileupSummary>>,
}
#[derive(Clone, Copy)]
enum Strategy {
    HomAlt,
    HomRef,
    UnscrupulousHomRef,
}
#[derive(Clone, Copy)]
struct SiteData {
    ref_count: i32,
    alt_count: i32,
    frequency: f64,
}
impl From<&PileupSummary> for SiteData {
    fn from(s: &PileupSummary) -> Self {
        Self {
            ref_count: s.getRefCount(),
            alt_count: s.getAltCount(),
            frequency: s.getAlleleFrequency(),
        }
    }
}
#[derive(Clone, Copy)]
enum Parameter {
    MinorFraction { contamination: f64 },
    Contamination,
}
struct Objective {
    sites: Vec<SiteData>,
    groups: Vec<(usize, f64)>,
    errorRate: f64,
    parameter: Parameter,
}
thread_local! {static OBJECTIVES:RefCell<Vec<Rc<Objective>>>=const{RefCell::new(Vec::new())};}
struct ActiveObjective;
impl Drop for ActiveObjective {
    fn drop(&mut self) {
        OBJECTIVES.with(|active| {
            active.borrow_mut().pop();
        });
    }
}
impl Objective {
    fn maximize(
        self,
        env: &mut JNIEnv,
        min: f64,
        max: f64,
        guess: f64,
        tolerance: f64,
        iterations: i32,
    ) -> HtsResult<(f64, f64)> {
        self.shared()
            .maximize(env, min, max, guess, tolerance, iterations)
    }
    fn shared(self) -> SharedObjective {
        SharedObjective(Rc::new(self))
    }
    fn likelihood(&self, env: &mut JNIEnv, variable: f64) -> HtsResult<f64> {
        let contamination = match self.parameter {
            Parameter::MinorFraction { contamination } => contamination,
            Parameter::Contamination => variable,
        };
        let per_site = self.groups.iter().flat_map(|&(size, maf)| {
            std::iter::repeat_n(match self.parameter {
                Parameter::MinorFraction { .. } => variable,
                _ => maf,
            }, size)
        });
        let likelihoods =
            genotypeLikelihoods(env, &self.sites, contamination, self.errorRate, per_site)?;
        let sums = likelihoods
            .iter()
            .map(|v| math_utils::sum(v))
            .collect::<Vec<_>>();
        let logs = api::transform(env, "logarithms", &sums)?;
        if matches!(self.parameter, Parameter::MinorFraction { .. }) {
            return Ok(api::stream_sum(logs));
        }
        let mut from = 0;
        let mut model = 0.0;
        for &(len, _) in &self.groups {
            let to = from + len;
            model += api::stream_sum(logs[from..to].iter().copied());
            from = to;
        }
        Ok(model)
    }
}
struct SharedObjective(Rc<Objective>);
impl SharedObjective {
    fn maximize(
        &self,
        env: &mut JNIEnv,
        min: f64,
        max: f64,
        guess: f64,
        tolerance: f64,
        iterations: i32,
    ) -> HtsResult<(f64, f64)> {
        OBJECTIVES.with(|active| active.borrow_mut().push(self.0.clone()));
        let _scope = ActiveObjective;
        optimization_utils::max(env, min, max, guess, tolerance, tolerance, iterations)
    }
}
pub fn evaluate(env: &mut JNIEnv, x: f64) -> Result<f64, String> {
    let objective = OBJECTIVES
        .with(|active| active.borrow().last().cloned())
        .ok_or("No active contamination optimizer")?;
    objective.likelihood(env, x).map_err(|x| x.to_string())
}

fn genotypeLikelihoods(
    env: &mut JNIEnv,
    sites: &[SiteData],
    c: f64,
    errorRate: f64,
    mafs: impl Iterator<Item = f64>,
) -> HtsResult<Vec<[f64; 4]>> {
    let mut n = Vec::with_capacity(sites.len() * 4);
    let mut k = Vec::with_capacity(sites.len() * 4);
    let mut p = Vec::with_capacity(sites.len() * 4);
    for (site, maf) in sites.iter().zip(mafs) {
        let f = site.frequency;
        let total = site.alt_count.wrapping_add(site.ref_count);
        for af in [errorRate / 3.0, maf, 1.0 - maf, 1.0 - errorRate] {
            n.push(total);
            k.push(site.alt_count);
            p.push((1.0 - c) * af + c * f);
        }
    }
    let probabilities = env.with_local_frame(8, |env| -> HtsResult<Vec<f64>> {
        let n = api::ints(env, &n)?;
        let k = api::ints(env, &k)?;
        let p = api::doubles(env, &p)?;
        let result = env
            .call_static_method(
                BINDINGS,
                "binomial",
                "([I[I[D)[D",
                &[(&n).into(), (&k).into(), (&p).into()],
            )?
            .l()?;
        api::read_doubles(env, result)
    })?;
    Ok(sites
        .iter()
        .zip(probabilities.as_chunks::<4>().0)
        .map(|(site, v)| {
            let f = site.frequency;
            let r = 1.0 - f;
            [
                (r * r) * v[0],
                (f * r) * v[1],
                (f * r) * v[2],
                (f * f) * v[3],
            ]
        })
        .collect())
}

impl ContaminationModel {
    pub(crate) fn new(env: &mut JNIEnv, sites: Rc<Vec<PileupSummary>>) -> HtsResult<Self> {
        let errorRate = Self::calculateErrorRate(&sites);
        let segments = contamination_segmenter::findSegments(env, &sites)?;
        let mut mafs = vec![0.5; segments.len()];
        let mut contamination = 0.0;
        for _ in 0..3 {
            for (maf, segment) in mafs.iter_mut().zip(&segments) {
                *maf = Self::calculateMinorAlleleFraction(
                    env,
                    contamination,
                    errorRate,
                    &sites,
                    segment,
                )?;
            }
            let selected = Self::getNonLOHSegments(&segments, &mafs);
            let mut data = Vec::new();
            let mut groups = Vec::new();
            for s in selected {
                data.extend(segments[s].iter().map(|&i| SiteData::from(&sites[i])));
                groups.push((segments[s].len(), mafs[s]));
            }
            contamination = Self::calculateContamination(
                env,
                Objective {
                    sites: data,
                    groups,
                    errorRate,
                    parameter: Parameter::Contamination,
                },
            )?;
        }
        Ok(Self {
            sites,
            segments,
            errorRate,
            contamination,
            minorAlleleFractions: mafs,
        })
    }
    fn calculateErrorRate(sites: &[PileupSummary]) -> f64 {
        let total = sites
            .iter()
            .fold(0i32, |n, s| n.wrapping_add(s.getTotalCount()));
        let other = sites
            .iter()
            .fold(0i32, |n, s| n.wrapping_add(s.getOtherAltCount()));
        // Keep the division a runtime operation, as in ddiv in the release.
        // Constant-folding 0/0 changes the raw NaN sign on x86_64.
        let denominator = std::hint::black_box(f64::from(total));
        1.5 * (f64::from(other) / denominator)
    }
    fn getNonLOHSegments(segments: &[Vec<usize>], mafs: &[f64]) -> Vec<usize> {
        let total = segments
            .iter()
            .fold(0i32, |n, s| n.wrapping_add(s.len() as i32));
        let mut threshold = INITIAL_MAF_THRESHOLD;
        while threshold > 0.0 {
            let included = mafs
                .iter()
                .enumerate()
                .filter_map(|(s, &m)| (m > threshold).then_some(s))
                .collect::<Vec<_>>();
            let size = included
                .iter()
                .fold(0i32, |n, &i| n.wrapping_add(segments[i].len() as i32));
            if f64::from(size) / f64::from(total) > 0.25 {
                return included;
            }
            threshold -= MAF_STEP_SIZE;
        }
        (0..segments.len()).collect()
    }
    fn calculateMinorAlleleFraction(
        env: &mut JNIEnv,
        c: f64,
        errorRate: f64,
        sites: &[PileupSummary],
        segment: &[usize],
    ) -> HtsResult<f64> {
        let obj = Objective {
            sites: segment.iter().map(|&i| SiteData::from(&sites[i])).collect(),
            groups: vec![(segment.len(), 0.)],
            errorRate,
            parameter: Parameter::MinorFraction { contamination: c },
        };
        Ok(obj.maximize(env, 0.1, 0.5, 0.4, 0.01, 20)?.0)
    }
    fn calculateContamination(env: &mut JNIEnv, objective: Objective) -> HtsResult<f64> {
        let objective = objective.shared();
        let mut best: Option<(f64, f64)> = None;
        for guess in INITIAL_GUESSES {
            let candidate = objective.maximize(env, 0., 0.5, guess, 1.0e-4, 30)?;
            if best.is_none_or(|(_, v)| api::double_cmp(candidate.1, v).is_gt()) {
                best = Some(candidate);
            }
        }
        Ok(best.expect("four original initial guesses").0)
    }
    pub(crate) fn segmentationRecords(&self) -> HtsResult<Vec<MinorAlleleFractionRecord>> {
        self.segments
            .iter()
            .zip(&self.minorAlleleFractions)
            .map(|(segment, &maf)| {
                let first = &self.sites[segment[0]];
                let last = &self.sites[*segment.last().expect("nonempty segment")];
                let interval =
                    SimpleInterval::new(Some(first.getContig()), first.getStart(), last.getEnd())
                        .map_err(|e| Failure(3, e.to_string()))?;
                Ok(MinorAlleleFractionRecord::new(Some(interval), maf))
            })
            .collect()
    }
    fn getType(
        &self,
        env: &mut JNIEnv,
        genotype: usize,
        minMaf: f64,
    ) -> HtsResult<Vec<&PileupSummary>> {
        let mut homs = Vec::new();
        for (segment, &maf) in self.segments.iter().zip(&self.minorAlleleFractions) {
            if maf <= minMaf || maf.is_nan() {
                continue;
            }
            let data = segment
                .iter()
                .map(|&i| SiteData::from(&self.sites[i]))
                .collect::<Vec<_>>();
            let likelihoods = genotypeLikelihoods(
                env,
                &data,
                self.contamination,
                self.errorRate,
                std::iter::repeat(maf),
            )?;
            for (&i, likelihood) in segment.iter().zip(likelihoods) {
                if likelihood[genotype] / math_utils::sum(&likelihood) > 0.5 {
                    homs.push(&self.sites[i]);
                }
            }
        }
        Ok(homs)
    }
    fn homAlts(&self, env: &mut JNIEnv, minMaf: f64) -> HtsResult<Vec<&PileupSummary>> {
        self.getType(env, 3, minMaf)
    }
    fn homRefs(&self, env: &mut JNIEnv, minMaf: f64) -> HtsResult<Vec<&PileupSummary>> {
        self.getType(env, 0, minMaf)
    }
    pub(crate) fn calculateContaminationFromHoms(
        &self,
        env: &mut JNIEnv,
        sites: &[PileupSummary],
    ) -> HtsResult<(f64, f64)> {
        let mut minMaf = INITIAL_MAF_THRESHOLD;
        while minMaf >= 0.0 {
            let strategy = if minMaf > 0.25 {
                Strategy::HomAlt
            } else if minMaf > 0.20 {
                Strategy::HomRef
            } else {
                Strategy::UnscrupulousHomRef
            };
            let (c, e) = self.estimate(env, strategy, sites, minMaf)?;
            if !c.is_nan() && e < c * 0.2 + 0.001 {
                return Ok((c, e));
            }
            minMaf -= MAF_STEP_SIZE;
        }
        let (c, e) = self.estimate(env, Strategy::UnscrupulousHomRef, sites, 0.)?;
        Ok(if c.is_nan() { (0., 1.) } else { (c, e) })
    }
    fn estimate(
        &self,
        env: &mut JNIEnv,
        strategy: Strategy,
        sites: &[PileupSummary],
        minMaf: f64,
    ) -> HtsResult<(f64, f64)> {
        let use_alt = matches!(strategy, Strategy::HomAlt);
        let candidates = match strategy {
            Strategy::HomAlt => self.homAlts(env, minMaf)?,
            Strategy::HomRef => self.homRefs(env, minMaf)?,
            Strategy::UnscrupulousHomRef => {
                let candidates = sites
                    .iter()
                    .filter(|s| s.getAltFraction() < 0.15)
                    .collect::<Vec<_>>();
                let af = candidates
                    .iter()
                    .map(|s| s.getAltFraction())
                    .collect::<Vec<_>>();
                let percentile = api::evaluate(
                    env,
                    "org/apache/commons/math3/stat/descriptive/rank/Percentile",
                    Some(100.0 * (1.0 - 0.1)),
                    &af,
                )?;
                let threshold = if percentile.is_nan() {
                    percentile
                } else {
                    0.1f64.max(percentile)
                };
                candidates
                    .into_iter()
                    .filter(|s| s.getAltFraction() <= threshold)
                    .collect()
            }
        };
        let retained = contamination_segmenter::subsetSites(env, sites, &candidates)?;
        let homs = retained.iter().map(|&i| &sites[i]).collect::<Vec<_>>();
        let tumorErrorRate = Self::calculateErrorRate(sites);
        let frequency = |s: &PileupSummary| {
            if use_alt {
                s.getRefFrequency()
            } else {
                s.getAlleleFrequency()
            }
        };
        let total = homs
            .iter()
            .fold(0i64, |n, s| n.wrapping_add(i64::from(s.getTotalCount())));
        let opposite = homs.iter().fold(0i64, |n, s| {
            n.wrapping_add(i64::from(if use_alt {
                s.getRefCount()
            } else {
                s.getAltCount()
            }))
        });
        let error = env
            .call_static_method(
                "java/lang/Math",
                "round",
                "(D)J",
                &[(total as f64 * tumorErrorRate / 3.0).into()],
            )?
            .j()?;
        let observed = opposite.wrapping_sub(error).max(0);
        let weighted = api::stream_sum(
            homs.iter()
                .map(|s| f64::from(s.getTotalCount()) * frequency(s)),
        );
        let estimate = observed as f64 / weighted;
        let coeff1 = api::stream_sum(
            homs.iter()
                .map(|s| frequency(s) * f64::from(s.getTotalCount())),
        );
        let coeff2 = api::stream_sum(homs.iter().map(|s| {
            let f = frequency(s);
            let d = f64::from(s.getTotalCount());
            f * (1.0 - f) * (d * d)
        }));
        let error_func = |c: f64| {
            if homs.is_empty() {
                1.0
            } else {
                (coeff1 * c * (1.0 - c) + coeff2 * c * c).sqrt() / weighted
            }
        };
        let upper = math_utils::binarySearchFindZero(
            |c| c - error_func(c) - estimate,
            estimate,
            1.0,
            PRECISION_FOR_STANDARD_ERROR,
        );
        let lower = math_utils::binarySearchFindZero(
            |c| c + error_func(c) - estimate,
            0.,
            estimate,
            PRECISION_FOR_STANDARD_ERROR,
        );
        let std_error = match (upper, lower) {
            (Some(a), Some(b)) if !a.is_nan() && !b.is_nan() => (a - estimate).max(estimate - b),
            (Some(_), Some(_)) => f64::NAN,
            _ => error_func(estimate),
        };
        Ok((
            if estimate.is_nan() {
                estimate
            } else {
                estimate.min(1.0)
            },
            std_error,
        ))
    }
}
