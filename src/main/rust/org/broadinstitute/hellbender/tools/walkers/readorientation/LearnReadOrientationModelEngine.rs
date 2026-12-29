//! Orientation-bias EM. The two likelihood terms are independent of the
//! iteration. Keep them separate to preserve Java's (log(pi) + af) + f1r2.
#![allow(non_snake_case)]
use crate::{
    alt_site_record::AltSiteRecord, artifact_prior::ArtifactPrior, artifact_state::ArtifactState,
    beta_binomial_distribution_native::{BetaBinomialDistribution, Observation},
    f1r2_filter_constants::{MIDDLE_INDEX, NUM_STATES},
    failure::HtsResult,
    natural_log_utils_native::normalizeFromLogToLinearSpace, nucleotide::Nucleotide,
    queryname_sam::exception, read_orientation::ReadOrientation,
};
use rupicard_jdk::java::lang::math;
use std::collections::HashMap;

type Counts = [f64; NUM_STATES];
type Likelihoods = ([f64; 5], [f64; 3]);
type Matrix = Vec<(usize, Nucleotide, f64)>;

pub(crate) struct Singleton {
    pub(crate) alt: Nucleotide,
    pub(crate) orientation: ReadOrientation,
    pub(crate) bins: Vec<f64>,
}

pub(crate) struct LearnReadOrientationModelEngine {
    alleleFractionPseudoCounts: [BetaBinomialDistribution; 5],
    altF1R2FractionPseudoCounts: [BetaBinomialDistribution; 3],
    observations: HashMap<(i32, i32, i32), usize>,
    likelihoods: Vec<Likelihoods>,
    log: fn(f64) -> f64,
    maxDepth: i32,
    convergenceThreshold: f64,
    maxEMIterations: i32,
}

pub(crate) fn getFlatPrior(refAllele: Nucleotide) -> HtsResult<Counts> {
    let impossible = ArtifactState::getRefToRefArtifacts(refAllele)?;
    let mut prior = [1.0 / (NUM_STATES - impossible.len()) as f64; NUM_STATES];
    for s in impossible {
        prior[s.ordinal()] = 0.0;
    }
    Ok(prior)
}

fn sum(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |s,&x| s+x)
}

impl LearnReadOrientationModelEngine {
    pub(crate) fn new(maxDepth:i32, maxEMIterations:i32, convergenceThreshold:f64,
                      log: fn(f64)->f64) -> HtsResult<Self> {
        let beta = BetaBinomialDistribution::new;
        Ok(Self {
            alleleFractionPseudoCounts:[
                beta(1.,9.)?, beta(3.,10000.)?, beta(5.,5.)?, beta(2.,5.)?, beta(10000.,3.)?
            ],
            altF1R2FractionPseudoCounts:[beta(100.,1.)?, beta(1.,100.)?, beta(10.,10.)?],
            observations:HashMap::new(), likelihoods:Vec::new(),
            maxDepth, maxEMIterations, convergenceThreshold, log,
        })
    }

    fn prepare(&mut self, depth:i32, alt:i32, f1r2:i32) -> HtsResult<usize> {
        let key = (depth, alt, f1r2);
        if let Some(&i) = self.observations.get(&key) {
            return Ok(i);
        }
        let fraction = Observation::new(depth,alt)?;
        let orientation = Observation::new(alt,f1r2)?;
        let af = self.alleleFractionPseudoCounts.each_ref().map(|d|d.logProbability(&fraction));
        let f1 = self.altF1R2FractionPseudoCounts.each_ref().map(|d|d.logProbability(&orientation));
        let i = self.likelihoods.len();
        self.likelihoods.push((af,f1));
        self.observations.insert(key,i);
        Ok(i)
    }

    fn computeResponsibilities(&self, refAllele:Nucleotide, altAllele:Nucleotide,
                               key:usize, logPrior:&Counts, givenNotHomRef:bool) -> HtsResult<Counts> {
        let (af, f1) = &self.likelihoods[key];
        let mut row = [f64::NEG_INFINITY; NUM_STATES];
        if altAllele != refAllele {
            let a = ArtifactState::getF1R2StateForAlt(altAllele)?.ordinal();
            let b = ArtifactState::getF2R1StateForAlt(altAllele)?.ordinal();
            row[a] = logPrior[a] + af[0] + f1[0];
            row[b] = logPrior[b] + af[0] + f1[1];
        }
        for (s,&term) in ArtifactState::getNonArtifactStates().iter().zip(&af[1..]) {
            let i = s.ordinal();
            row[i] = logPrior[i] + term + f1[2];
        }
        if givenNotHomRef {
            row[ArtifactState::HOM_REF.ordinal()]=f64::NEG_INFINITY;
        }
        normalizeFromLogToLinearSpace(&mut row,self.log)?;
        Ok(row)
    }

    /// Inference on a called variant conditions on a non-reference genotype.
    /// The EM loop above and below still includes HOM_REF during training.
    pub(crate) fn computeResponsibilitiesForVariant(&mut self, refAllele:Nucleotide,
             altAllele:Nucleotide, altDepth:i32, altF1R2Depth:i32, depth:i32,
             artifactPrior:&Counts)->HtsResult<Counts> {
        ArtifactState::getRefToRefArtifacts(refAllele)?;
        let mut logPrior=[f64::NEG_INFINITY;NUM_STATES];
        for state in ArtifactState::getStates() {
            if state.isArtifact() && (state.getAltAlleleOfArtifact()!=altAllele || refAllele==altAllele) {
                continue;
            }
            let index=state.ordinal();
            let value=artifactPrior[index];
            if !(0.0..=1.0).contains(&value) {
                return Err(exception("java.lang.IllegalArgumentException",
                    format!("statePrior must be a probability but got {value:.6}")));
            }
            logPrior[index]=(self.log)(value);
        }
        let id=self.prepare(depth,altDepth,altF1R2Depth)?;
        self.computeResponsibilities(refAllele,altAllele,id,&logPrior,true)
    }

    // Keep each histogram reduction independent, as in MathUtils.sumArrayFunction.
    // Empty bins of official histograms multiply finite probabilities by +0.0.
    fn takeEstep(&self, refAllele:Nucleotide, matrix:&Matrix, logPrior:&Counts) -> HtsResult<Counts> {
        let mut effective = [0.;NUM_STATES];
        for &(id, alt, count) in matrix {
            let row = self.computeResponsibilities(refAllele,alt,id,logPrior,false)?;
            for (total,value) in effective.iter_mut().zip(row) {
                *total += count * value;
            }
        }
        Ok(effective)
    }

    fn takeMstep(design:Counts, singletons:Counts, reference:Counts, pseudocounts:Counts) -> Counts {
        let mut weights = [0.;NUM_STATES];
        for i in 0..NUM_STATES {
            weights[i] = design[i] + singletons[i] + reference[i] + pseudocounts[i];
        }
        let total = sum(&weights);
        weights.map(|v|v/total)
    }

    pub(crate) fn learnPriorForArtifactStates(&mut self, context:&str, reference:&[f64],
            singletons:&[Singleton], records:&[AltSiteRecord]) -> HtsResult<ArtifactPrior> {
        let refAllele = Nucleotide::decode(context.as_bytes()[MIDDLE_INDEX]);
        let pseudocounts = getFlatPrior(refAllele)?;
        let numRefExamples = sum(reference) as i32;
        let numAltExamples = singletons.iter().fold(records.len() as i32,
            |n,h|n.wrapping_add(sum(&h.bins) as i32));
        if self.maxDepth <= 0 {
            return Err(exception("org.apache.commons.math3.exception.NotStrictlyPositiveException",
                format!("{} is smaller than, or equal to, the minimum (0)",self.maxDepth)));
        }
        let maxDepth = self.maxDepth as usize;
        let mut refs = Matrix::new();
        for (depth,&count) in reference.iter().enumerate().skip(1).take(maxDepth) {
            if count != 0. {
                refs.push((self.prepare(depth as i32,0,0)?,refAllele,count));
            }
        }
        let mut design = Matrix::with_capacity(records.len());
        for rec in records {
            let key = self.prepare(rec.getDepth(),rec.getAltCount(),rec.getAltF1R2())?;
            design.push((key,rec.getAltAllele(),1.));
        }
        let mut histograms = Vec::with_capacity(singletons.len());
        for h in singletons {
            let mut bins = Matrix::new();
            let f1 = i32::from(h.orientation == ReadOrientation::F1R2);
            for (depth,&count) in h.bins.iter().enumerate().skip(1).take(maxDepth) {
                if count != 0. {
                    bins.push((self.prepare(depth as i32,1,f1)?,h.alt,count));
                }
            }
            histograms.push(bins);
        }
        let mut statePrior = pseudocounts;
        let mut iteration = 0;
        loop {
            let old = statePrior;
            let logPrior = statePrior.map(self.log);
            let refCounts = self.takeEstep(refAllele,&refs,&logPrior)?;
            let designCounts = self.takeEstep(refAllele,&design,&logPrior)?;
            let mut singletonCounts = [0.;NUM_STATES];
            for h in &histograms {
                let counts = self.takeEstep(refAllele,h,&logPrior)?;
                for i in 0..NUM_STATES {
                    singletonCounts[i] += counts[i];
                }
            }
            statePrior = Self::takeMstep(designCounts,singletonCounts,refCounts,pseudocounts);
            let mut distance = 0.;
            for i in 0..NUM_STATES {
                let delta = old[i] - statePrior[i];
                distance += delta * delta;
            }
            iteration += 1;
            if !(math::sqrt(distance) > self.convergenceThreshold && iteration < self.maxEMIterations) {
                break;
            }
        }
        Ok(ArtifactPrior::new(context.to_owned(), statePrior,
            numRefExamples.wrapping_add(numAltExamples),numAltExamples))
    }
}
