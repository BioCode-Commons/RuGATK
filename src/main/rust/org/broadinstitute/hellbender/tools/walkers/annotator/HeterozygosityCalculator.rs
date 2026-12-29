//! Diploid heterozygote and allele counts used by AS_InbreedingCoeff.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genotype_utils_native::isCalledAndDiploidWithLikelihoodsOrWithGQ,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, GenotypeLikelihoods, VariantContext};

pub(crate) struct HeterozygosityCalculator {
    sampleCount: i32,
    hetCounts: Vec<f64>,
    alleleCounts: Vec<f64>,
}

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

fn likelihoods(g: &Genotype, n: usize, math: &Log10Math, values: &mut Vec<f64>) -> HtsResult<()> {
    values.clear();
    if let Some(pl) = g.getPL() {
        values.extend(pl.iter().map(|&v| f64::from(v) / -10.0));
    } else {
        // GenotypeUtils.makeApproximateDiploidLog10LikelihoodsFromGQ.
        // PLOIDY_2_HOM_VAR_SCALE_FACTOR = round(30 / -10.0 / log10(0.5)).
        let het = g.getGQ();
        let hom = het.wrapping_mul(10);
        for second in 0..n {
            for first in 0..=second {
                let phred = if second == 0 { 0 } else if first == 0 { het } else { hom };
                values.push(f64::from(phred) / -10.0);
            }
        }
    }
    // MathUtils.normalizeFromLog10ToLinearSpace divides each rescaled
    // probability by the linear sum, in the original PL order.
    let max = values.iter().copied().reduce(f64::max)
        .ok_or_else(|| error("java.lang.IllegalArgumentException: array may not be empty"))?;
    let mut sum = 0.0;
    for value in values.iter_mut() {
        *value = (math.pow10)(*value - max);
        sum += *value;
    }
    for value in values {
        *value /= sum;
    }
    Ok(())
}

impl HeterozygosityCalculator {
    pub(crate) fn new(vc: &VariantContext, math: &Log10Math) -> HtsResult<Self> {
        let n = vc.getAlleles().len();
        let mut counts = Self {
            sampleCount: -1,
            hetCounts: vec![0.0; n],
            alleleCounts: vec![0.0; n],
        };
        if vc.isVariant() {
            counts.doGenotypeCalculations(vc, math)?;
        }
        Ok(counts)
    }

    fn doGenotypeCalculations(&mut self, vc: &VariantContext, math: &Log10Math) -> HtsResult<()> {
        self.sampleCount = 0;
        let n = self.alleleCounts.len();
        let mut values = Vec::new();
        for g in vc.getGenotypes().iterator().map_err(error)? {
            if !isCalledAndDiploidWithLikelihoodsOrWithGQ(g) {
                continue;
            }
            self.sampleCount += 1;
            // The normalized PL vector is invariant across alternate alleles.
            likelihoods(g, n, math, &mut values)?;
            for alt in 1..n {
                for other in 0..n {
                    let i = GenotypeLikelihoods::calculatePLindex(
                        other.min(alt) as i32, other.max(alt) as i32,
                    ) as usize;
                    let p = *values.get(i).ok_or_else(|| error(format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", values.len()
                    )))?;
                    if other == alt {
                        self.alleleCounts[alt] += 2.0 * p;
                    } else {
                        self.hetCounts[alt] += p;
                        self.alleleCounts[alt] += p;
                        self.alleleCounts[0] += p;
                    }
                }
                // The reference term is added once for each alternate.
                self.alleleCounts[0] += 2.0 * values[0];
            }
        }
        Ok(())
    }

    pub(crate) fn getHetCount(&self, index: usize) -> f64 {
        self.hetCounts.get(index).copied().unwrap_or(0.0)
    }
    pub(crate) fn getAlleleCount(&self, index: usize) -> f64 {
        self.alleleCounts.get(index).copied().unwrap_or(0.0)
    }
    pub(crate) fn getSampleCount(&self) -> i32 {
        self.sampleCount
    }
}
