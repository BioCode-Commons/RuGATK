//! GATKVariantContextUtils.makeGenotypeCall, USE_POSTERIOR_PROBABILITIES.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::GENOTYPE_PRIOR_KEY,
    genotype_prior_calculator::GenotypePriorCalculator,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantAttribute,
};
use rupicard_jdk::java::lang::math::min_f64;

fn maxElementIndex(values: &[f64]) -> usize {
    let mut best = 0;
    for i in 1..values.len() {
        if values[i] > values[best] {
            best = i;
        }
    }
    best
}

/// MathUtils.log10sumLog10 has different rounding from log10SumLog10:
/// the 1.0 is added *after* reducing every non-maximum term.
fn log10sumLog10(math: &Log10Math, values: &[f64]) -> HtsResult<f64> {
    if values.len() < 2 {
        return Ok(values.first().copied().unwrap_or(f64::NEG_INFINITY));
    }
    let best = maxElementIndex(values);
    let max = values[best];
    if max == f64::NEG_INFINITY {
        return Ok(max);
    }
    let mut sum = 0.;
    for (i, &x) in values.iter().enumerate() {
        if i != best {
            sum += (math.pow10)(x - max);
        }
    }
    let sum = 1. + sum;
    if !sum.is_finite() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: log10p values must be non-infinite and non-NAN"
                .into(),
        ));
    }
    Ok(max + (math.log10)(sum))
}

pub fn getGQLog10FromPosteriors(bestGenotypeIndex: i32, values: &[f64]) -> HtsResult<f64> {
    if bestGenotypeIndex < 0 || values.len() <= 1 {
        return Ok(1.0);
    }
    let best = bestGenotypeIndex as usize;
    let math = crate::genotype_gvcfs_native::genotypingMath();
    let sum=match values.len(){
        2=>return Ok(values[usize::from(best==0)]),
        3 if best<3=>math.log10SumLog10Pair(values[(best+2)%3],values[(best+1)%3]),
        _ if best==0=>math.log10SumLog10(&values[1..])?,
        n if best==n-1=>math.log10SumLog10(&values[..best])?,
        n if best<n=>math.log10SumLog10Pair(log10sumLog10(&math,&values[..best])?,log10sumLog10(&math,&values[best+1..])?),
        n=>return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {best} out of bounds for length {n}"))),
    };
    Ok(min_f64(0., sum))
}

fn formatGP(gp: f64) -> String {
    let mut formatted = formatTwoDecimals(gp);
    if formatted.ends_with('0') {
        formatted.pop();
        if formatted.ends_with('0') {
            formatted.pop();
            formatted.pop();
        }
    }
    formatted
}

fn attribute(gb: &mut GenotypeBuilder, key: &str, values: &[f64]) -> HtsResult<()> {
    // HTSJDK encodes the stream's Object[] as a comma-delimited sequence.
    // This is the immutable sequence of its formatted string elements.
    let entries = values
        .iter()
        .map(|&x| VariantAttribute::String(formatGP(if x == 0.0 { 0.0 } else { x * -10.0 })))
        .collect();
    gb.attribute(key, VariantAttribute::List(entries))
        .map_err(|e| Failure(3, e.to_string()))?;
    Ok(())
}

pub(crate) fn makeGenotypeCall(
    gb: &mut GenotypeBuilder,
    likelihoods: Option<&[f64]>,
    alleles: &[Allele],
    originalGT: &Genotype,
    gpc: Option<&GenotypePriorCalculator>,
) -> HtsResult<bool> {
    if super::noData(gb, originalGT) {
        return Ok(false);
    }
    let gpc=gpc.ok_or_else(||Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: cannot uses posteriors without an genotype prior calculator present".into()))?;
    let ploidy = originalGT.getPloidy();
    let priors = gpc.getLog10Priors(ploidy, alleles)?;
    let gl = likelihoods.ok_or_else(|| {
        Failure(
            3,
            "java.lang.NullPointerException: Cannot read the array length because \"b\" is null"
                .into(),
        )
    })?;
    if priors.len() != gl.len() {
        return Err(Failure(
            3,
            format!(
                "org.apache.commons.math3.exception.DimensionMismatchException: {} != {}",
                priors.len(),
                gl.len()
            ),
        ));
    }
    let mut posterior: Vec<_> = priors.iter().zip(gl).map(|(&a, &b)| a + b).collect();
    let max = posterior[maxElementIndex(&posterior)];
    for x in &mut posterior {
        *x -= max;
    }
    attribute(gb, "GP", &posterior)?;
    attribute(gb, GENOTYPE_PRIOR_KEY, &priors)?;
    // The original search uses the array after in-place scaling.
    let best = maxElementIndex(&posterior) as i32;
    gb.log10PError(getGQLog10FromPosteriors(best, &posterior)?);
    let counts = crate::genotypes_cache::get(ploidy, best).map_err(|s| Failure(3, s.into()))?;
    let mut calls = Vec::with_capacity(ploidy as usize);
    for &(i, n) in counts.allele_counts() {
        calls.extend(std::iter::repeat_n(alleles[i as usize].clone(), n as usize));
    }
    gb.alleles(calls);
    Ok(true)
}
