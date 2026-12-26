//! VariantRecalibrator model generation, evaluation and culprit selection.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gaussian_mixture_model::GaussianMixtureModel,
    math_utils_native::reciprocalEstimate,
    queryname_sam::exception,
    variant_datum::VariantDatum,
    variant_recalibrator_argument_collection::VariantRecalibratorArgumentCollection as Settings,
    variant_walker::native::user,
};
pub(crate) use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use rupicard_jdk::java::{lang::math, util::random::Random};

pub(crate) fn log10(x: f64) -> f64 {
    math::log10_with_reciprocal(x, reciprocalEstimate)
}
pub(crate) fn ln(x: f64) -> f64 {
    math::log_with_reciprocal(x, reciprocalEstimate)
}

pub(crate) fn generateModel(
    data: &[VariantDatum],
    rows: &[usize],
    k: i32,
    cfg: &Settings,
    rng: &mut Random,
) -> HtsResult<GaussianMixtureModel> {
    if rows.is_empty() {
        return Err(user("No data found."));
    }
    if k <= 0 {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("maxGaussians must be a positive integer but found: {k}"),
        ));
    }
    if cfg.SHRINKAGE <= 0.
        || cfg.DIRICHLET_PARAMETER <= 0.
        || cfg.PRIOR_COUNTS <= data[rows[0]].annotations.len() as f64 - 1.
    {
        return Err(Failure(
            69,
            "VQSR requires positive shape parameters for this native digamma implementation".into(),
        ));
    }
    let mut model =
        GaussianMixtureModel::new(k as usize, rows.len(), data[rows[0]].annotations.len());
    variationalBayesExpectationMaximization(&mut model, data, rows, cfg, rng)?;
    Ok(model)
}

fn variationalBayesExpectationMaximization(
    model: &mut GaussianMixtureModel,
    data: &[VariantDatum],
    rows: &[usize],
    cfg: &Settings,
    rng: &mut Random,
) -> HtsResult<()> {
    model.initializeRandomModel(data, rows, cfg, rng)?;
    model.normalizePMixtureLog10();
    model.expectationStep(data, rows)?;
    for iteration in 1..=cfg.MAX_ITERATIONS {
        model.maximizationStep(data, rows, cfg);
        let change = model.normalizePMixtureLog10();
        model.expectationStep(data, rows)?;
        if iteration > 2 && change < 2e-3 {
            break;
        }
    }
    model.evaluateFinalModelParameters(data, rows);
    Ok(())
}

/// False means failedToConverge, as opposed to errors during model training.
pub(crate) fn evaluateData(
    data: &mut [VariantDatum],
    model: &mut GaussianMixtureModel,
    contrast: bool,
    rng: &mut Random,
) -> HtsResult<bool> {
    for g in &mut model.gaussians {
        if !g.precomputeDenominatorForEvaluation().unwrap_or(false) {
            return Ok(false);
        }
    }
    for d in data {
        let lod = model.evaluateDatum(d, rng)?;
        if lod.is_nan() {
            return Ok(false);
        }
        d.lod = if !contrast {
            lod
        } else if d.lod.is_infinite() {
            -20000. + rng.nextDouble() * -20000.
        } else {
            d.prior + d.lod - lod
        };
    }
    Ok(true)
}

pub(crate) fn calculateWorstPerformingAnnotation(
    data: &mut [VariantDatum],
    good: &mut GaussianMixtureModel,
    bad: &mut GaussianMixtureModel,
) -> HtsResult<()> {
    for d in data {
        let mut min = f64::MAX;
        d.worstValue = -1.;
        d.worstAnnotation = None;
        for i in 0..d.annotations.len() {
            if d.isNull[i] {
                continue;
            }
            let diff =
                good.evaluateDatumInOneDimension(d, i)? - bad.evaluateDatumInOneDimension(d, i)?;
            if diff < min {
                d.worstAnnotation = Some(i);
                d.worstValue = d.annotations[i];
                min = diff;
            }
        }
    }
    Ok(())
}
