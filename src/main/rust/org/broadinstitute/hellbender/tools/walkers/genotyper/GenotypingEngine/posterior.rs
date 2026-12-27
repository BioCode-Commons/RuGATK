//! Optional posterior-based QUAL update after the initial site decision.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    genotype_index_calculator::flat_counts::alleleCountsToIndex,
    math_utils_native::log10OneMinusPow10,
    quality_utils::phredSum,
    variant_context_getters_native::getAttributeAsDoubleArray,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, Genotype, GenotypesContext};
use rupicard_jdk::java::lang::math::{exp_f64, max_f64};

fn hasPosteriors(gc: &GenotypesContext) -> HtsResult<bool> {
    Ok(gc
        .iterator()
        .map_err(super::error)?
        .any(|g| g.hasExtendedAttribute("GP")))
}

fn at(values: &[f64], i: i32) -> HtsResult<f64> {
    values.get(i as usize).copied().ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                values.len()
            ),
        )
    })
}

fn extractPNoAlt(span: Option<i32>, gt: &Genotype) -> HtsResult<f64> {
    let gp = getAttributeAsDoubleArray(gt, "GP", f64::NAN)?;
    let posteriors = gp.as_deref().unwrap_or(&[f64::NAN]);
    let no_alt = if let Some(index) = span {
        let ploidy = gt.getPloidy();
        let mut non_variant = Vec::with_capacity(ploidy as usize + 1);
        for n in 0..=ploidy {
            let i = alleleCountsToIndex(&[0, ploidy - n, index, n]).map_err(super::error)?;
            non_variant.push(at(posteriors, i)?);
        }
        max_f64(0., phredSum(&non_variant)?)
    } else {
        at(posteriors, 0)?
    };
    Ok(no_alt - max_f64(0., phredSum(posteriors)?))
}

pub fn phredNoVariantPosteriorProbability(
    alleles: &[Allele],
    gc: &GenotypesContext,
) -> HtsResult<f64> {
    let span = alleles
        .iter()
        .position(|a| a == &Allele::SPAN_DEL)
        .map(|i| i as i32);
    let mut total = f64::NAN;
    for gt in gc.iterator().map_err(super::error)? {
        let p = extractPNoAlt(span, gt)?;
        if !p.is_nan() {
            total = if total.is_nan() { p } else { total + p };
        }
    }
    Ok(total)
}

/// Invoke only when usePosteriorProbabilitiesToCalculateQual is enabled.
/// None keeps the original log10PError. LowQual and emission have already
/// been decided and are not recalculated with this replacement value.
pub fn posteriorQualUpdate(
    alleles: &[Allele],
    gc: &GenotypesContext,
    siteIsMonomorphic: bool,
    annotateAllSitesWithPLs: bool,
) -> HtsResult<Option<f64>> {
    if !hasPosteriors(gc)? {
        return Ok(None);
    }
    let log10NoVariantPosterior = phredNoVariantPosteriorProbability(alleles, gc)? * -0.1;
    let qualUpdate = if !siteIsMonomorphic || annotateAllSitesWithPLs {
        log10NoVariantPosterior + 0.0
    } else {
        log10OneMinusPow10(log10NoVariantPosterior, exp_f64) + 0.0
    };
    Ok((!qualUpdate.is_nan()).then_some(qualUpdate))
}
