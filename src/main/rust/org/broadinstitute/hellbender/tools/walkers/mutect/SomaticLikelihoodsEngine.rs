//! Variational Dirichlet posteriors and log evidence on allele-by-read likelihoods.
#![allow(non_snake_case)]
use commons_math::special::log_gamma;
pub fn logDirichletNormalization(dirichletParams: &[f64]) -> f64 {
    let logNumerator = log_gamma(dirichletParams.iter().fold(0., |sum, x| sum + x));
    let logDenominator = dirichletParams
        .iter()
        .fold(0., |sum, &x| sum + log_gamma(x));
    logNumerator - logDenominator
}

// Mutect2's RealMatrix has an allele per row and a read per column.
// Keep those row slices borrowed throughout the variational iteration.
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    dirichlet::effectiveLogMultinomialWeights,
    failure::HtsResult,
    likelihood_matrix::LikelihoodMatrix,
    natural_log_utils_native::normalizeFromLogToLinearSpace,
    queryname_sam::exception,
    somatic_clustering_model::{ln, streamSum},
};
use commons_math::special::digamma;
pub const CONVERGENCE_THRESHOLD: f64 = 0.001;
const NEGLIGIBLE_RESPONSIBILITY: f64 = 1e-10;

/// The Java Dirichlet constructor accepts signed zero. Commons Math 3.5
/// evaluates digamma(0) as digamma(1) - 1/0, respecting the zero sign.
fn logWeights(alpha: &[f64], result: &mut [f64]) -> HtsResult<()> {
    if alpha.is_empty() {
        return Err(illegalArgument(
            "Dirichlet parameters must have at least one element",
        ));
    }
    if !alpha.iter().all(|&x| x >= 0.) {
        return Err(illegalArgument("Dirichlet parameters may not be negative"));
    }
    if !alpha.iter().all(|x| x.is_finite()) {
        return Err(illegalArgument("Dirichlet parameters must be finite"));
    }
    let psi = |x: f64| if x == 0. { -1. / x } else { digamma(x) };
    let digammaOfSum = psi(alpha.iter().fold(0., |s, x| s + x));
    for (w, &a) in result.iter_mut().zip(alpha) {
        *w = effectiveLogMultinomialWeights(psi(a), digammaOfSum);
    }
    Ok(())
}

fn posteriors(
    rows: &[&[f64]],
    read: usize,
    logWeights: &[f64],
    values: &mut [f64],
) -> HtsResult<()> {
    for ((x, &prior), row) in values.iter_mut().zip(logWeights).zip(rows) {
        *x = prior + row[read];
    }
    normalizeFromLogToLinearSpace(values, ln)
}

fn effectiveCountsInto(
    logLikelihoods: LikelihoodMatrix<'_>,
    dirichletPrior: &[f64],
    weights: Option<&[f64]>,
    effectiveLogWeights: &mut [f64],
    unweighted: &mut [f64],
    result: &mut [f64],
) -> HtsResult<()> {
    logWeights(dirichletPrior, effectiveLogWeights)?;
    if logLikelihoods.evidenceCount() == 0 {
        // sumArrayFunction evaluates column zero even for an empty range.
        return Err(exception(
            "org.apache.commons.math3.exception.OutOfRangeException",
            "column index (0)",
        ));
    }
    let rows = logLikelihoods.rows();
    if dirichletPrior.len() != rows.len() {
        return Err(exception(
            "org.apache.commons.math3.exception.DimensionMismatchException",
            format!("{} != {}", dirichletPrior.len(), rows.len()),
        ));
    }
    for read in 0..logLikelihoods.evidenceCount() as usize {
        posteriors(rows, read, effectiveLogWeights, unweighted)?;
        if let Some(weights) = weights {
            let &w = weights.get(read).ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {read} out of bounds for length {}", weights.len()),
                )
            })?;
            for x in &mut *unweighted {
                *x *= w;
            }
        }
        // MathUtils.sumArrayFunction takes the first column directly.
        if read == 0 {
            result.copy_from_slice(unweighted);
        } else {
            for (sum, &x) in result.iter_mut().zip(unweighted.iter()) {
                *sum += x;
            }
        }
    }
    Ok(())
}

pub fn getEffectiveCounts(
    logLikelihoods: LikelihoodMatrix<'_>,
    dirichletPrior: &[f64],
    weights: Option<&[f64]>,
) -> HtsResult<Vec<f64>> {
    let mut counts = vec![0.; logLikelihoods.rows().len()];
    effectiveCountsInto(
        logLikelihoods,
        dirichletPrior,
        weights,
        &mut vec![0.; dirichletPrior.len()],
        &mut vec![0.; counts.len()],
        &mut counts,
    )?;
    Ok(counts)
}

fn iterate(
    logLikelihoods: LikelihoodMatrix<'_>,
    priorPseudocounts: &[f64],
    weights: Option<&[f64]>,
    effectiveLogWeights: &mut [f64],
    unweighted: &mut [f64],
) -> HtsResult<Vec<f64>> {
    let numberOfAlleles = logLikelihoods.rows().len();
    if numberOfAlleles != priorPseudocounts.len() {
        return Err(illegalArgument("Must have one pseudocount per allele."));
    }
    let mut dirichletPosterior = vec![1.; numberOfAlleles];
    let mut newDirichletPosterior = vec![0.; numberOfAlleles];
    loop {
        effectiveCountsInto(
            logLikelihoods,
            &dirichletPosterior,
            weights,
            effectiveLogWeights,
            unweighted,
            &mut newDirichletPosterior,
        )?;
        let (mut distance, mut sum) = (0., 0.);
        for ((x, &prior), &old) in newDirichletPosterior
            .iter_mut()
            .zip(priorPseudocounts)
            .zip(&dirichletPosterior)
        {
            *x += prior;
            distance += (old - *x).abs();
            sum += *x;
        }
        if distance / sum < CONVERGENCE_THRESHOLD {
            return Ok(newDirichletPosterior);
        }
        std::mem::swap(&mut dirichletPosterior, &mut newDirichletPosterior);
    }
}

pub fn alleleFractionsPosterior(
    logLikelihoods: LikelihoodMatrix<'_>,
    priorPseudocounts: &[f64],
    weights: Option<&[f64]>,
) -> HtsResult<Vec<f64>> {
    let n = logLikelihoods.rows().len();
    iterate(
        logLikelihoods,
        priorPseudocounts,
        weights,
        &mut vec![0.; n],
        &mut vec![0.; n],
    )
}

pub fn logEvidence(
    logLikelihoods: LikelihoodMatrix<'_>,
    priorPseudocounts: &[f64],
) -> HtsResult<f64> {
    let rows = logLikelihoods.rows();
    let mut logAlleleFractions = vec![0.; rows.len()];
    let mut responsibilities = vec![0.; rows.len()];
    let posterior = iterate(
        logLikelihoods,
        priorPseudocounts,
        None,
        &mut logAlleleFractions,
        &mut responsibilities,
    )?;
    let priorContribution = logDirichletNormalization(priorPseudocounts);
    let posteriorContribution = -logDirichletNormalization(&posterior);
    logWeights(&posterior, &mut logAlleleFractions)?;
    let mut likelihoodsAndEntropyContribution = 0.;
    for r in 0..logLikelihoods.evidenceCount() as usize {
        posteriors(rows, r, &logAlleleFractions, &mut responsibilities)?;
        // Arrays.stream(...).sum() compensates, while IndexRange.sum does not.
        let entropyContribution = streamSum(responsibilities.iter().copied().map(xLogx));
        likelihoodsAndEntropyContribution +=
            likelihoodsContribution(rows, r, &responsibilities) - entropyContribution;
    }
    Ok(priorContribution + posteriorContribution + likelihoodsAndEntropyContribution)
}

fn likelihoodsContribution(rows: &[&[f64]], r: usize, responsibilities: &[f64]) -> f64 {
    rows.iter()
        .zip(responsibilities)
        .fold(0., |result, (row, &z)| {
            result
                + if z < NEGLIGIBLE_RESPONSIBILITY {
                    0.
                } else {
                    row[r] * z
                }
        })
}
fn xLogx(x: f64) -> f64 {
    if x < 1e-8 {
        0.
    } else {
        x * ln(x)
    }
}
