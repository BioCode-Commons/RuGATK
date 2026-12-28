//! SomaticClusteringModel: allele-fraction mixture inference for FilterMutectCalls.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_cluster::AlleleFractionCluster,
    annotation_utils_native::formatFourDecimals,
    beta_binomial_cluster::BetaBinomialCluster,
    beta_distribution_shape::BetaDistributionShape,
    failure::HtsResult,
    math_utils_native::reciprocalEstimate,
    mutect2_filtering_engine_native::posteriorProbabilityOfError,
    natural_log_utils_native::{logSumExpWith, normalizeFromLogToLinearSpace},
    somatic_datum::Datum,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::lang::{double, math};

const MAX_INDEL_SIZE_IN_PRIOR_MAP: i32 = 10;
const INITIAL_HIGH_AF_WEIGHT: f64 = 0.01;

/// The filters borrow this same model throughout the traversal. A record is
/// first scored against the learned parameters, then added to the training
/// data. No filter sees a transient copy or a partially learned iteration.
pub struct SomaticClusteringModel(std::cell::RefCell<ClusteringState>);

struct ClusteringState {
    logVariantPriors: [f64; 21],
    outsidePriors: std::cell::RefCell<Vec<(i32, f64)>>,
    data: Vec<Datum>,
    obviousArtifactCount: i32,
    clustersHaveBeenInitialized: bool,
    callableSites: Option<f64>,
    logVariantVsArtifactPrior: f64,
    clusters: Vec<Box<dyn AlleleFractionCluster>>,
    logClusterWeights: Vec<f64>,
}
pub(crate) fn streamSum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut compensation, mut simple) = (0., 0., 0.);
    for v in values {
        let tmp = v - compensation;
        let next = sum + tmp;
        compensation = (next - sum) - tmp;
        sum = next;
        simple += v;
    }
    let corrected = sum - compensation;
    if corrected.is_nan() && simple.is_infinite() {
        simple
    } else {
        corrected
    }
}
pub(crate) fn ln(x: f64) -> f64 {
    math::log_with_reciprocal(x, reciprocalEstimate)
}

impl ClusteringState {
    pub fn new(
        logSnvPrior: f64,
        logIndelPrior: f64,
        initialLogPriorOfVariantVersusArtifact: f64,
    ) -> HtsResult<Self> {
        let mut priors = [logIndelPrior; 21];
        priors[MAX_INDEL_SIZE_IN_PRIOR_MAP as usize] = logSnvPrior;
        Ok(Self {
            logVariantPriors: priors,
            outsidePriors: std::cell::RefCell::default(),
            data: Vec::new(),
            obviousArtifactCount: 0,
            clustersHaveBeenInitialized: false,
            callableSites: None,
            logVariantVsArtifactPrior: initialLogPriorOfVariantVersusArtifact,
            clusters: vec![
                Box::new(BetaBinomialCluster::new(BetaDistributionShape::FLAT_BETA)),
                Box::new(BetaBinomialCluster::new(BetaDistributionShape::new(
                    10., 1.,
                )?)),
            ],
            // The release uses Math.log1p(+0.01), not the log of 1 - 0.01.
            logClusterWeights: vec![INITIAL_HIGH_AF_WEIGHT.ln_1p(), ln(INITIAL_HIGH_AF_WEIGHT)],
        })
    }
    pub fn indelLength(vc: &VariantContext, altIndex: usize) -> HtsResult<i32> {
        let alt = vc.getAlternateAlleles().get(altIndex).ok_or_else(|| {
            crate::queryname_sam::exception(
                "java.lang.IndexOutOfBoundsException",
                format!(
                    "Index {} out of bounds for length {}",
                    altIndex + 1,
                    vc.getAlleles().len()
                ),
            )
        })?;
        Ok((alt.length() as i32).wrapping_sub(vc.getReference().length() as i32))
    }
    fn priorForLength(&self, length: i32) -> f64 {
        // Divide the prior for an SNV by its three possible substitutions.
        // The metadata writer reports the joint, unadjusted SNV prior.
        self.rawPrior(length) + if length == 0 { -ln(3.) } else { 0. }
    }
    fn rawPrior(&self, length: i32) -> f64 {
        if (-MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP).contains(&length) {
            self.logVariantPriors[(length + MAX_INDEL_SIZE_IN_PRIOR_MAP) as usize]
        } else {
            // An outlying indel caches the lowest prior on its first
            // observation, even if EM later changes in-range priors.
            let mut outside = self.outsidePriors.borrow_mut();
            if let Some((_, p)) = outside.iter().find(|(n, _)| *n == length) {
                return *p;
            }
            let p = self
                .logVariantPriors
                .iter()
                .copied()
                .chain(outside.iter().map(|(_, v)| *v))
                .fold(f64::INFINITY, math::min_f64);
            outside.push((length, p));
            p
        }
    }
    pub fn getLogPriorOfSomaticVariant(
        &self,
        vc: &VariantContext,
        altIndex: usize,
    ) -> HtsResult<f64> {
        Ok(self.priorForLength(Self::indelLength(vc, altIndex)?))
    }
    pub fn getLogPriorOfVariantVersusArtifact(&self) -> f64 {
        self.logVariantVsArtifactPrior
    }
    pub fn probabilityOfSequencingError(&self, datum: &Datum) -> HtsResult<f64> {
        let likelihoods = self
            .clusters
            .iter()
            .zip(&self.logClusterWeights)
            .map(|(c, w)| w + c.correctedLogLikelihood(datum))
            .collect::<Vec<_>>();
        let variantLogLikelihood = logSumExpWith(&likelihoods, ln)?;
        posteriorProbabilityOfError(
            variantLogLikelihood,
            self.priorForLength(datum.getIndelLength()),
        )
    }
    fn logClusterLikelihoods(&self, totalCount: i32, altCount: i32) -> HtsResult<Vec<f64>> {
        self.clusters
            .iter()
            .zip(&self.logClusterWeights)
            .map(|(c, w)| Ok(w + c.logLikelihood(totalCount, altCount)?))
            .collect()
    }
    pub fn logLikelihoodGivenSomatic(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        logSumExpWith(&self.logClusterLikelihoods(totalCount, altCount)?, ln)
    }
    pub fn backgroundProbGivenSomatic(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        let mut values = self.logClusterLikelihoods(totalCount, altCount)?;
        normalizeFromLogToLinearSpace(&mut values, ln)?;
        Ok(values[0])
    }
    pub fn clusteringMetadata(&self) -> Vec<(String, String)> {
        let mut result = Vec::with_capacity(21 + self.clusters.len());
        for n in -MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP {
            let kind = match n.cmp(&0) {
                std::cmp::Ordering::Equal => "SNV".to_owned(),
                std::cmp::Ordering::Less => format!("deletion of length {}", n.abs()),
                std::cmp::Ordering::Greater => format!("insertion of length {n}"),
            };
            result.push((
                format!("Ln prior of {kind}"),
                double::toString(self.rawPrior(n)),
            ));
        }
        let mut indices = (2..self.clusters.len()).collect::<Vec<_>>();
        indices.sort_by(|&a, &b| self.logClusterWeights[b].total_cmp(&self.logClusterWeights[a]));
        for i in (0..2).chain(indices) {
            let key = match i {
                0 => "Background beta-binomial cluster",
                1 => "High-AF beta-binomial cluster",
                _ => "Binomial cluster",
            };
            let weight = formatFourDecimals(math::exp_f64(self.logClusterWeights[i]));
            result.push((
                key.into(),
                format!("weight = {}, {}", weight, self.clusters[i].toString()),
            ));
        }
        result
    }
}

use crate::{
    binomial_cluster::BinomialCluster, queryname_sam::exception,
    variant_walker_base_native::internal,
};
use commons_math::distribution::BinomialDistribution;
use rupicard_jdk::java::util::hash_map::HashMap as JavaMap;
use std::path::Path;
const NUM_INITIALIZATION_QUANTILES: usize = 50;
const MIN_QUANTILE_INDEX_FOR_MAKING_CLUSTER: usize = 5;
const NUM_ITERATIONS: usize = 5;
const MAX_BINOMIAL_CLUSTERS: usize = 5;
const REGULARIZING_PSEUDOCOUNT: f64 = 1.;
const OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD: f64 = 0.9;
pub const MAX_FRACTION_OF_BACKGROUND_TO_SPLIT_OFF: f64 = 0.9;

fn compare(a: f64, b: f64) -> std::cmp::Ordering {
    match (a.is_nan(), b.is_nan()) {
        (false, false) => a.total_cmp(&b),
        (a, b) => a.cmp(&b),
    }
}

impl ClusteringState {
    pub fn withStats(
        logSnvPrior: f64,
        logIndelPrior: f64,
        initialLogPriorOfVariantVersusArtifact: f64,
        stats: &Path,
    ) -> HtsResult<Self> {
        let mut model = Self::new(
            logSnvPrior,
            logIndelPrior,
            initialLogPriorOfVariantVersusArtifact,
        )?;
        if stats.exists() {
            model.callableSites = crate::mutect_stats_native::MutectStats::readFromFile(stats)?
                .into_iter()
                .find(|s| s.statistic == "callable")
                .map(|s| s.value);
        }
        if model.callableSites.is_some_and(|x| x < 1.) {
            eprintln!("WARN  SomaticClusteringModel - No callable sites found in Mutect stats.  Running without the full somatic clustering model.  Something is seriously wrong!");
            model.callableSites = None;
        }
        Ok(model)
    }
    fn record(
        &mut self,
        tumorADs: &mut [i32],
        tumorLogOdds: Option<&[f64]>,
        artifactProbabilities: Option<&[f64]>,
        nonSomaticProbabilities: Option<&[f64]>,
        vc: &VariantContext,
    ) -> HtsResult<()> {
        if tumorADs.len() != vc.getAlleles().len() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "tumorADs must have one entry per allele including the ref allele",
            ));
        }
        let alts = vc.getAlternateAlleles();
        for (d, a) in tumorADs[1..].iter_mut().zip(alts) {
            if a.isSymbolic() {
                *d = 0;
            }
        }
        let total = tumorADs.iter().copied().map(i64::from).sum::<i64>() as i32;
        let tumorLogOdds = tumorLogOdds.ok_or_else(|| {
            exception("java.lang.NullPointerException", "Cannot read the array length because \"tumorLogOdds\" is null")
        })?;
        for (i, &lod) in tumorLogOdds.iter().enumerate() {
            let get = |array: Option<&[f64]>, name: &str| {
                let array = array.ok_or_else(|| exception(
                    "java.lang.NullPointerException",
                    format!("Cannot invoke \"java.util.List.get(int)\" because \"{name}\" is null"),
                ))?;
                array.get(i).copied().ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {i} out of bounds for length {}", array.len()),
                    )
                })
            };
            if alts
                .get(i)
                .ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!(
                            "Index {} out of bounds for length {}",
                            i + 1,
                            tumorADs.len()
                        ),
                    )
                })?
                .isSymbolic()
            {
                continue;
            }
            let artifact = get(artifactProbabilities, "artifactProbabilities")?;
            if artifact > OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD {
                self.obviousArtifactCount = self.obviousArtifactCount.wrapping_add(1);
                continue;
            }
            let nonSomatic = get(nonSomaticProbabilities, "nonSomaticProbabilities")?;
            if nonSomatic > OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD {
                continue;
            }
            self.data.push(Datum::new(
                lod,
                artifact,
                nonSomatic,
                tumorADs[i + 1],
                total,
                Self::indelLength(vc, i)?,
            ))
        }
        Ok(())
    }
    fn probabilityOfSomaticVariant(&self, d: &Datum) -> HtsResult<f64> {
        Ok((1. - d.getArtifactProb())
            * (1. - d.getNonSequencingErrorProb())
            * (1. - self.probabilityOfSequencingError(d)?))
    }

    fn initializeClusters(&mut self) -> HtsResult<()> {
        if self.clustersHaveBeenInitialized {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Clusters have already been initialized.",
            ));
        }
        // Freeze these probabilities across candidate splits. Quantile selection
        // below deliberately recomputes them with each updated model.
        let somatic = self
            .data
            .iter()
            .map(|d| self.probabilityOfSomaticVariant(d))
            .collect::<HtsResult<Vec<_>>>()?;
        let mut previousBIC = f64::NEG_INFINITY;
        for _ in 0..MAX_BINOMIAL_CLUSTERS {
            let oldWeights = self.logClusterWeights.clone();
            let background = self
                .data
                .iter()
                .zip(&somatic)
                .map(|(d, p)| {
                    Ok(*p * self.backgroundProbGivenSomatic(d.getTotalCount(), d.getAltCount())?)
                })
                .collect::<HtsResult<Vec<_>>>()?;
            let quantiles = self.calculateAlleleFractionQuantiles()?;
            let responsibilities =
                self.calculateQuantileBackgroundResponsibilities(&quantiles, &background)?;
            let peaks = Self::calculatePeaksAndMasses(&quantiles, &responsibilities);
            let Some(&(peak, mass)) =
                peaks
                    .iter()
                    .reduce(|a, b| if compare(a.1, b.1).is_lt() { b } else { a })
            else {
                break;
            };
            if peak < quantiles[MIN_QUANTILE_INDEX_FOR_MAKING_CLUSTER.min(quantiles.len() - 1)] {
                break;
            }
            let totalMass = streamSum(peaks.iter().map(|pair| pair.1));
            let fraction = math::min_f64(MAX_FRACTION_OF_BACKGROUND_TO_SPLIT_OFF, mass / totalMass);
            let next = ln(fraction) + self.logClusterWeights[0];
            let background = fraction.ln_1p() + self.logClusterWeights[0];
            self.clusters.push(Box::new(BinomialCluster::new(peak)?));
            self.logClusterWeights.push(next);
            self.logClusterWeights[0] = background;
            for _ in 0..NUM_ITERATIONS {
                self.performEMIteration(false)?;
            }
            let mut likelihood = 0.;
            for (d, p) in self.data.iter().zip(&somatic) {
                likelihood +=
                    p * self.logLikelihoodGivenSomatic(d.getTotalCount(), d.getAltCount())?;
            }
            let count = somatic.iter().fold(0., |sum, p| sum + p);
            let currentBIC = likelihood - 2. * self.clusters.len() as f64 * ln(count);
            if currentBIC < previousBIC {
                // Only restore the old weights, not the updated parameters of
                // surviving clusters. This distinction affects the next pass.
                self.clusters.pop();
                self.logClusterWeights = oldWeights;
                break;
            }
            previousBIC = currentBIC;
        }
        self.clustersHaveBeenInitialized = true;
        Ok(())
    }
    fn calculateAlleleFractionQuantiles(&self) -> HtsResult<Vec<f64>> {
        let mut observations = self
            .data
            .iter()
            .map(|d| {
                Ok((
                    f64::from(d.getAltCount()) / f64::from(d.getTotalCount()),
                    self.probabilityOfSomaticVariant(d)?,
                ))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        observations.sort_by(|a, b| compare(a.0, b.0));
        let step =
            streamSum(observations.iter().map(|p| p.1)) / NUM_INITIALIZATION_QUANTILES as f64;
        let mut boundary = step;
        let mut cumulative = 0.;
        let mut quantiles = Vec::with_capacity(NUM_INITIALIZATION_QUANTILES);
        for (fraction, p) in observations {
            cumulative += p;
            if cumulative > boundary {
                if quantiles
                    .last()
                    .is_none_or(|&previous| !compare(previous, fraction).is_eq())
                {
                    quantiles.push(fraction);
                }
                while cumulative > boundary {
                    let next = boundary + step;
                    if next == boundary {
                        return Err(exception(
                            "java.lang.IllegalArgumentException",
                            "Somatic quantile step does not advance",
                        ));
                    }
                    boundary = next;
                }
            }
        }
        Ok(quantiles)
    }
    fn calculateQuantileBackgroundResponsibilities(
        &self,
        quantiles: &[f64],
        background: &[f64],
    ) -> HtsResult<Vec<f64>> {
        let mut totals = vec![0.; quantiles.len()];
        for (d, &p) in self.data.iter().zip(background) {
            let n = d.getTotalCount();
            for (x, &fraction) in totals.iter_mut().zip(quantiles) {
                let b = BinomialDistribution::new(n, fraction).map_err(internal)?;
                *x += b.probability_35(d.getAltCount()) * p * f64::from(n.wrapping_add(1));
            }
        }
        Ok(totals)
    }
    fn calculatePeaksAndMasses(quantiles: &[f64], totals: &[f64]) -> Vec<(f64, f64)> {
        let mut peaks = Vec::new();
        let (mut mass, mut peak, mut maximum) = (0., 0., 0.);
        for (q, (&fraction, &r)) in quantiles.iter().zip(totals).enumerate() {
            let (left, prior) = if q == 0 {
                (0., 0.)
            } else {
                (totals[q - 1], quantiles[q - 1])
            };
            let right = totals.get(q + 1).copied().unwrap_or(0.);
            mass += (fraction - prior) * (left + r) / 2.;
            if r > maximum {
                peak = fraction;
                maximum = r
            }
            let l = compare(r, left);
            let h = compare(r, right);
            let localMin = l.is_lt() && h.is_le() || l.is_le() && h.is_lt();
            if localMin && q > 0 || q + 1 == quantiles.len() {
                peaks.push((peak, mass));
                mass = 0.;
                peak = fraction;
                maximum = r;
            }
        }
        peaks
    }

    pub fn learnAndClearAccumulatedData(&mut self) -> HtsResult<()> {
        if !self.clustersHaveBeenInitialized {
            self.initializeClusters()?
        }
        for _ in 0..NUM_ITERATIONS {
            self.performEMIteration(true)?;
        }
        self.data.clear();
        self.obviousArtifactCount = 0;
        Ok(())
    }
    fn performEMIteration(&mut self, updateSomaticPriors: bool) -> HtsResult<()> {
        // The JDK iteration order matters to DoubleStream.sum, in particular
        // when variant counts for insertions and deletions share buckets.
        let mut counts: JavaMap<i32, f64> = JavaMap::new();
        for length in -MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP {
            counts.put(length, 0.).map_err(internal)?;
        }
        let mut responsibilities = self
            .clusters
            .iter()
            .map(|_| Vec::with_capacity(self.data.len()))
            .collect::<Vec<_>>();
        let mut totals = vec![0.; self.clusters.len()];
        for d in &self.data {
            let p = self.probabilityOfSomaticVariant(d)?;
            let k = d.getIndelLength();
            if let Some(value) = counts.getMut(&k).map_err(internal)? {
                *value += p
            } else {
                counts.put(k, p).map_err(internal)?;
            }
            let mut v = self.logClusterLikelihoods(d.getTotalCount(), d.getAltCount())?;
            normalizeFromLogToLinearSpace(&mut v, ln)?;
            for (i, x) in v.into_iter().enumerate() {
                let weighted = x * p;
                totals[i] += weighted;
                responsibilities[i].push(weighted);
            }
        }
        for x in &mut totals {
            *x += REGULARIZING_PSEUDOCOUNT
        }
        let sum = totals.iter().fold(0., |s, x| s + x);
        if !(sum >= 0.) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "Values in probability array sum to a negative number {}",
                    double::toString(sum)
                ),
            ));
        }
        for (w, x) in self.logClusterWeights.iter_mut().zip(totals) {
            *w = ln(x / sum)
        }
        if updateSomaticPriors {
            let artifacts = f64::from(self.obviousArtifactCount)
                + streamSum(self.data.iter().map(Datum::getArtifactProb));
            let variants = streamSum(counts.values().map_err(internal)?.copied());
            self.logVariantVsArtifactPrior = ln((variants + REGULARIZING_PSEUDOCOUNT)
                / (variants + artifacts + REGULARIZING_PSEUDOCOUNT * 2.));
            if let Some(sites) = self.callableSites {
                for n in -MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP {
                    let count = counts.get(&n).map_err(internal)?.copied().unwrap_or(0.);
                    let floor = if n == 0 { 1e-8 } else { 1e-9 };
                    self.logVariantPriors[(n + MAX_INDEL_SIZE_IN_PRIOR_MAP) as usize] =
                        ln(math::max_f64(count / sites, floor));
                }
            }
        }
        for (cluster, r) in self.clusters.iter_mut().zip(responsibilities) {
            cluster.learn(&self.data, &r)?;
        }
        Ok(())
    }
}

impl SomaticClusteringModel {
    pub fn new(
        logSnvPrior: f64,
        logIndelPrior: f64,
        initialLogPriorOfVariantVersusArtifact: f64,
    ) -> HtsResult<Self> {
        ClusteringState::new(logSnvPrior, logIndelPrior, initialLogPriorOfVariantVersusArtifact)
            .map(|state| Self(state.into()))
    }

    pub fn withStats(
        logSnvPrior: f64,
        logIndelPrior: f64,
        initialLogPriorOfVariantVersusArtifact: f64,
        stats: &Path,
    ) -> HtsResult<Self> {
        ClusteringState::withStats(
            logSnvPrior, logIndelPrior, initialLogPriorOfVariantVersusArtifact, stats,
        ).map(|state| Self(state.into()))
    }

    pub fn indelLength(vc: &VariantContext, altIndex: usize) -> HtsResult<i32> {
        ClusteringState::indelLength(vc, altIndex)
    }
    pub fn getLogPriorOfSomaticVariant(&self, vc: &VariantContext, altIndex: usize) -> HtsResult<f64> {
        self.0.borrow().getLogPriorOfSomaticVariant(vc, altIndex)
    }
    pub fn getLogPriorOfVariantVersusArtifact(&self) -> f64 {
        self.0.borrow().getLogPriorOfVariantVersusArtifact()
    }
    pub fn probabilityOfSequencingError(&self, datum: &Datum) -> HtsResult<f64> {
        self.0.borrow().probabilityOfSequencingError(datum)
    }
    pub fn logLikelihoodGivenSomatic(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        self.0.borrow().logLikelihoodGivenSomatic(totalCount, altCount)
    }
    pub fn backgroundProbGivenSomatic(&self, totalCount: i32, altCount: i32) -> HtsResult<f64> {
        self.0.borrow().backgroundProbGivenSomatic(totalCount, altCount)
    }
    pub fn clusteringMetadata(&self) -> Vec<(String, String)> {
        self.0.borrow().clusteringMetadata()
    }
    pub fn record(
        &self,
        tumorADs: &mut [i32],
        tumorLogOdds: &[f64],
        artifactProbabilities: &[f64],
        nonSomaticProbabilities: &[f64],
        vc: &VariantContext,
    ) -> HtsResult<()> {
        self.recordNullable(
            tumorADs, Some(tumorLogOdds), Some(artifactProbabilities), Some(nonSomaticProbabilities), vc,
        )
    }
    pub(crate) fn recordNullable(
        &self,
        tumorADs: &mut [i32],
        tumorLogOdds: Option<&[f64]>,
        artifactProbabilities: Option<&[f64]>,
        nonSomaticProbabilities: Option<&[f64]>,
        vc: &VariantContext,
    ) -> HtsResult<()> {
        self.0.borrow_mut().record(
            tumorADs, tumorLogOdds, artifactProbabilities, nonSomaticProbabilities, vc,
        )
    }
    pub fn learnAndClearAccumulatedData(&self) -> HtsResult<()> {
        self.0.borrow_mut().learnAndClearAccumulatedData()
    }
}
