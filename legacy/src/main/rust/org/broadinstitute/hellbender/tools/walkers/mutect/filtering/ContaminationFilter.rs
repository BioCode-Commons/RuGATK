//! Per-allele likelihood calculation in ContaminationFilter.calculateErrorProbabilityForAlleles.
#![allow(non_snake_case)]
use crate::math_utils::{binomialProbability, square, BinomialMethods};
use jni::{errors::Result, objects::JDoubleArray, JNIEnv};

/// The release allocates separate arrays and commits these four results in order.
/// Keep the stores observable if a later distribution or array access throws.
pub struct AlleleLikelihoodArrays<'j> {
    pub single_contaminant: JDoubleArray<'j>,
    pub many_contaminants: JDoubleArray<'j>,
    pub log_contaminant: JDoubleArray<'j>,
    pub log_odds: JDoubleArray<'j>,
    pub log_somatic: JDoubleArray<'j>,
}

/// One iteration of the likelihood loop. The following loop in the original
/// method applies the somatic model's prior and combines posteriors by depth.
pub fn calculateAlleleLikelihoods(
    env: &mut JNIEnv,
    allele_frequency: f64,
    total_ad: i32,
    alt_ad: i32,
    contamination: f64,
    arrays: &AlleleLikelihoodArrays,
    index: i32,
) -> Result<()> {
    let methods = BinomialMethods::resolve(env)?;
    let heterozygous = 2.0 * allele_frequency * (1.0 - allele_frequency)
        * binomialProbability(env, &methods, total_ad, alt_ad, contamination / 2.0)?;
    let homozygous = square(allele_frequency)
        * binomialProbability(env, &methods, total_ad, alt_ad, contamination)?;
    let single = heterozygous + homozygous;
    env.set_double_array_region(&arrays.single_contaminant, index, &[single])?;

    let many = binomialProbability(env, &methods, total_ad, alt_ad, contamination * allele_frequency)?;
    env.set_double_array_region(&arrays.many_contaminants, index, &[many])?;
    let max = env.call_static_method("java/lang/Math", "max", "(DD)D", &[single.into(), many.into()])?.d()?;
    let log_contaminant = env.call_static_method("java/lang/Math", "log", "(D)D", &[max.into()])?.d()?;
    env.set_double_array_region(&arrays.log_contaminant, index, &[log_contaminant])?;
    let mut somatic = [0.0];
    env.get_double_array_region(&arrays.log_somatic, index, &mut somatic)?;
    env.set_double_array_region(&arrays.log_odds, index, &[somatic[0] - log_contaminant])
}
