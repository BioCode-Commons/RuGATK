//! StrandArtifactFilter E steps and the one-dimensional Beta-prior M step.
#![allow(non_snake_case)]
use crate::{
    beta_binomial_distribution_native::{BetaBinomialDistribution, Observation},
    error_probabilities::ErrorProbabilities,
    failure::HtsResult,
    gatk_vcf_constants as keys,
    math_utils_native::Log10Math,
    mutect2_allele_filter_native::{self, Mutect2AlleleFilter},
    mutect2_filter::Mutect2Filter,
    mutect_error_type::ErrorType,
    optimization_utils_native::max_with_tolerances,
    qual_quantizer::log10,
    queryname_sam::exception,
    somatic_clustering_model::{ln, streamSum},
    strand_bias_utils_native::getSBsForAlleles,
    variant_walker_base_native::internal,
};
use commons_math::combinatorics::{binomial_coefficient_log, factorial_log};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use rupicard_jdk::java::lang::math::exp_f64;
use std::cell::{Cell, RefCell};
const MATH: Log10Math = Log10Math {
    exp: exp_f64,
    log10,
    pow10,
    factorialLog: factorial_log,
};
const INITIAL_ALPHA_STRAND: f64 = 1.;
const INITIAL_BETA_STRAND: f64 = 20.;
const BETA_SEQ_SNV: f64 = 1000.;
const BETA_SEQ_SHORT_INDEL: f64 = 5000.;
const BETA_SEQ_LONG_INDEL: f64 = 50000.;
const LONG_INDEL_SIZE: i32 = 3;
const LONGEST_STRAND_ARTIFACT_INDEL_SIZE: i32 = 4;
const INITIAL_STRAND_ARTIFACT_PRIOR: f64 = 0.001;
const ARTIFACT_PSEUDOCOUNT: f64 = 1.;
const NON_ARTIFACT_PSEUDOCOUNT: f64 = 1000.;

pub struct StrandArtifactFilter {
    alphaStrand: Cell<f64>,
    betaStrand: Cell<f64>,
    strandArtifactPrior: Cell<f64>,
    eSteps: RefCell<Vec<EStep>>,
}
#[derive(Clone, Copy)]
pub struct EStep {
    forwardArtifactResponsibility: f64,
    reverseArtifactResponsibility: f64,
    forwardCount: i32,
    reverseCount: i32,
    forwardAltCount: i32,
    reverseAltCount: i32,
}
impl EStep {
    pub fn new(
        forwardArtifactResponsibility: f64,
        reverseArtifactResponsibility: f64,
        forwardCount: i32,
        reverseCount: i32,
        forwardAltCount: i32,
        reverseAltCount: i32,
    ) -> Self {
        Self {
            forwardArtifactResponsibility,
            reverseArtifactResponsibility,
            forwardCount,
            reverseCount,
            forwardAltCount,
            reverseAltCount,
        }
    }
    pub fn getForwardArtifactResponsibility(&self) -> f64 {
        self.forwardArtifactResponsibility
    }
    pub fn getReverseArtifactResponsibility(&self) -> f64 {
        self.reverseArtifactResponsibility
    }
    pub fn getArtifactProbability(&self) -> f64 {
        self.forwardArtifactResponsibility + self.reverseArtifactResponsibility
    }
    pub fn getForwardCount(&self) -> i32 {
        self.forwardCount
    }
    pub fn getReverseCount(&self) -> i32 {
        self.reverseCount
    }
    pub fn getForwardAltCount(&self) -> i32 {
        self.forwardAltCount
    }
    pub fn getReverseAltCount(&self) -> i32 {
        self.reverseAltCount
    }
}
impl Default for StrandArtifactFilter {
    fn default() -> Self {
        Self::new()
    }
}
impl StrandArtifactFilter {
    pub fn new() -> Self {
        Self {
            alphaStrand: Cell::new(INITIAL_ALPHA_STRAND),
            betaStrand: Cell::new(INITIAL_BETA_STRAND),
            strandArtifactPrior: Cell::new(INITIAL_STRAND_ARTIFACT_PRIOR),
            eSteps: RefCell::default(),
        }
    }
    pub fn calculateArtifactProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<EStep>> {
        let mut sb = getSBsForAlleles(vc)?;
        if sb.len() <= 1 {
            return Ok(Vec::new());
        }
        let alleles = vc.getAlleles();
        let mut n = 0;
        sb.retain(|_| {
            let keep = !alleles.get(n).is_some_and(|a| a.isSymbolic());
            n += 1;
            keep
        });
        let total = |col: usize| {
            sb.iter().try_fold(0i32, |sum, row| {
                row.get(col).map(|v| sum.wrapping_add(*v)).ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {col} out of bounds for length {}", row.len()),
                    )
                })
            })
        };
        let forward = total(0)?;
        let reverse = total(1)?;
        // The Java implementation removes symbolic rows but indexes indel sizes
        // using the unpruned alternate list.
        sb.iter()
            .skip(1)
            .enumerate()
            .map(|(i, counts)| {
                let allele = vc.getAlternateAlleles().get(i).ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!(
                            "Index {i} out of bounds for length {}",
                            vc.getAlternateAlleles().len()
                        ),
                    )
                })?;
                let size = (vc.getReference().length() as i32)
                    .wrapping_sub(allele.length() as i32)
                    .wrapping_abs();
                if counts.iter().fold(0i32, |s, x| s.wrapping_add(*x)) == 0
                    || size > LONGEST_STRAND_ARTIFACT_INDEL_SIZE
                {
                    Ok(EStep::new(0., 0., forward, reverse, counts[0], counts[1]))
                } else {
                    self.strandArtifactProbability(
                        self.strandArtifactPrior.get(),
                        forward,
                        reverse,
                        counts[0],
                        counts[1],
                        size,
                    )
                }
            })
            .collect()
    }
    pub fn strandArtifactProbability(
        &self,
        prior: f64,
        forward: i32,
        reverse: i32,
        fwdAlt: i32,
        revAlt: i32,
        indelSize: i32,
    ) -> HtsResult<EStep> {
        let a = self.alphaStrand.get();
        let b = self.betaStrand.get();
        let betaSeq = if indelSize == 0 {
            BETA_SEQ_SNV
        } else if indelSize < LONG_INDEL_SIZE {
            BETA_SEQ_SHORT_INDEL
        } else {
            BETA_SEQ_LONG_INDEL
        };
        let artifact = BetaBinomialDistribution::new(a, b)?;
        let f = Observation::new(forward, fwdAlt)?;
        let r = Observation::new(reverse, revAlt)?;
        let error = BetaBinomialDistribution::new(1., betaSeq)?;
        let forwardLog = artifact.logProbability(&f) + error.logProbability(&r);
        let reverseLog = artifact.logProbability(&r) + error.logProbability(&f);
        let total = forward.wrapping_add(reverse);
        let alt = fwdAlt.wrapping_add(revAlt);
        let noneLog = binomial_coefficient_log(forward, fwdAlt).map_err(internal)?
            + binomial_coefficient_log(reverse, revAlt).map_err(internal)?
            - binomial_coefficient_log(total, alt).map_err(internal)?
            + BetaBinomialDistribution::new(1., 1.)?.logProbability(&Observation::new(total, alt)?);
        let logPrior = ln(prior / 2.);
        let log10e = log10(std::f64::consts::E);
        let mut probabilities = [
            (forwardLog + logPrior) * log10e,
            (reverseLog + logPrior) * log10e,
            (noneLog + ln(1. - prior)) * log10e,
        ];
        MATH.normalizeLog10(&mut probabilities)?;
        Ok(EStep::new(
            pow10(probabilities[0]),
            pow10(probabilities[1]),
            forward,
            reverse,
            fwdAlt,
            revAlt,
        ))
    }

    fn learnParameters(&self) -> HtsResult<()> {
        let steps = self.eSteps.borrow();
        let potential = steps
            .iter()
            .filter(|x| x.getArtifactProbability() > 0.1)
            .collect::<Vec<_>>();
        let artifacts = streamSum(potential.iter().map(|e| e.getArtifactProbability()));
        let nonArtifacts = streamSum(steps.iter().map(|e| 1. - e.getArtifactProbability()));
        self.strandArtifactPrior.set(
            (artifacts + ARTIFACT_PSEUDOCOUNT)
                / (artifacts + ARTIFACT_PSEUDOCOUNT + nonArtifacts + NON_ARTIFACT_PSEUDOCOUNT),
        );
        let alt = streamSum(potential.iter().map(|e| {
            e.forwardArtifactResponsibility * f64::from(e.forwardAltCount)
                + e.reverseArtifactResponsibility * f64::from(e.reverseAltCount)
        }));
        let depth = streamSum(potential.iter().map(|e| {
            e.forwardArtifactResponsibility * f64::from(e.forwardCount)
                + e.reverseArtifactResponsibility * f64::from(e.reverseCount)
        }));
        let mean =
            (alt + INITIAL_ALPHA_STRAND) / (depth + INITIAL_ALPHA_STRAND + INITIAL_BETA_STRAND);
        // The counts, including the binomial coefficients, are invariant across
        // evaluations. Keep the original order of the compensated stream sum.
        let entries = potential
            .into_iter()
            .map(|e| {
                Ok((
                    e,
                    Observation::new(e.forwardCount, e.forwardAltCount)?,
                    Observation::new(e.reverseCount, e.reverseAltCount)?,
                ))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let ratio = 1. / mean - 1.;
        let alpha = max_with_tolerances(
            |alpha| {
                let model = BetaBinomialDistribution::new(alpha, ratio * alpha)?;
                Ok(streamSum(entries.iter().map(|(e, f, r)| {
                    e.forwardArtifactResponsibility * model.logProbability(f)
                        + e.reverseArtifactResponsibility * model.logProbability(r)
                })))
            },
            0.01,
            100.,
            INITIAL_ALPHA_STRAND,
            0.01,
            0.01,
            100,
        )?
        .point;
        self.alphaStrand.set(alpha);
        self.betaStrand.set(ratio * alpha);
        Ok(())
    }
}
impl Mutect2Filter for StrandArtifactFilter {
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn filterName(&self) -> &'static str {
        keys::STRAND_ARTIFACT_FILTER_NAME
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::AS_SB_TABLE_KEY]
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::STRAND_QUAL_KEY)
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
    fn accumulateDataForLearning(
        &self,
        vc: &VariantContext,
        _: &ErrorProbabilities<'_>,
    ) -> HtsResult<()> {
        if vc.hasAttribute(keys::AS_SB_TABLE_KEY) {
            let next = self.calculateArtifactProbabilities(vc)?;
            self.eSteps.borrow_mut().extend(next);
        }
        Ok(())
    }
    fn learnParametersAndClearAccumulatedData(&self) -> HtsResult<()> {
        self.learnParameters()?;
        self.clearAccumulatedData();
        Ok(())
    }
    fn clearAccumulatedData(&self) {
        self.eSteps.borrow_mut().clear();
    }
}
impl Mutect2AlleleFilter for StrandArtifactFilter {
    fn calculateErrorProbabilityForAlleles(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        Ok(self
            .calculateArtifactProbabilities(vc)?
            .iter()
            .map(EStep::getArtifactProbability)
            .collect())
    }
}
