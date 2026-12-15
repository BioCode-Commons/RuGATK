//! GATK 4.7.0.0 genotype likelihoods in canonical unphased genotype order.
#![allow(non_snake_case)]

use crate::{
    genotype_allele_counts::GenotypeAlleleCounts, likelihood_matrix::LikelihoodMatrix,
    pairhmm::Log10Math,
};
use jni::{objects::JObject, JNIEnv};

/// Return the original HTSJDK GenotypeLikelihoods constructed from the Rust-computed vector.
/// The JVM must provide the release's HTSJDK and Commons Math classes.
pub fn log10GenotypeLikelihoods<'local>(
    ploidy: u32,
    log10AlleleLikelihoods: LikelihoodMatrix<'_>,
    math: &Log10Math<'_>,
    env: &mut JNIEnv<'local>,
) -> Result<JObject<'local>, String> {
    let values = computeLog10GenotypeLikelihoods(ploidy, log10AlleleLikelihoods, math, env)?;
    let array = env
        .new_double_array(values.len() as i32)
        .map_err(|e| e.to_string())?;
    let array = env.auto_local(array);
    env.set_double_array_region(&*array, 0, &values)
        .map_err(|e| e.to_string())?;
    env.call_static_method(
        "htsjdk/variant/variantcontext/GenotypeLikelihoods",
        "fromLog10Likelihoods",
        "([D)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
        &[(&*array).into()],
    )
    .and_then(|v| v.l())
    .map_err(|e| e.to_string())
}

pub fn computeLog10GenotypeLikelihoods(
    ploidy: u32,
    log10AlleleLikelihoods: LikelihoodMatrix<'_>,
    math: &Log10Math<'_>,
    env: &mut JNIEnv<'_>,
) -> Result<Vec<f64>, String> {
    math.ops.check()?;
    let read_count = log10AlleleLikelihoods.evidenceCount() as usize;
    let allele_count = log10AlleleLikelihoods.numberOfAlleles() as u32;
    let rows = log10AlleleLikelihoods.rows();
    let triallelic = allele_count > 2 && ploidy > 2;
    let mut per_read = if triallelic {
        vec![0.0; read_count]
    } else {
        Vec::new()
    };
    let scaled = if triallelic {
        Some(rescaledNonLogLikelihoods(
            log10AlleleLikelihoods,
            math,
            env,
        )?)
    } else {
        None
    };

    // The embedded HC already holds the pinned Commons Math classes. Use the
    // current JVM for the genotype count and advance a single object, as in
    // GenotypeAlleleCounts.iterator in 4.7.0.0.
    #[cfg(feature = "htsjdk-jni")]
    let count = crate::genotype_index_calculator::in_process::genotypeCount(
        env,
        crate::genotype_math::java_int(ploidy)?,
        crate::genotype_math::java_int(allele_count)?,
    )?;
    #[cfg(not(feature = "htsjdk-jni"))]
    let count = crate::genotype_index_calculator::genotypeCount(ploidy, allele_count)?;
    let mut result = Vec::with_capacity(count as usize);
    let mut genotype = GenotypeAlleleCounts::first(ploidy);
    for index in 0..count {
        if index > 0 {
            genotype.increase();
        }
        let log10_likelihood = match genotype.allele_counts() {
            [(allele, _)] => rows[*allele as usize].iter().fold(0.0, |sum, v| sum + v),
            [(a1, count1), (a2, _)] => {
                let log_count1 = math.ops.log10(f64::from(*count1));
                let log_count2 = math.ops.log10(f64::from(ploidy - count1));
                let mut sum = 0.0;
                for (&first, &second) in rows[*a1 as usize].iter().zip(rows[*a2 as usize]) {
                    sum += math.approximateLog10SumLog10(first + log_count1, second + log_count2);
                }
                sum - (read_count as f64) * math.ops.log10(f64::from(ploidy))
            }
            alleles => {
                // In the source the empty genotype dereferences the null work buffer.
                let (linear, scale) = scaled.as_ref().ok_or("java.lang.NullPointerException")?;
                per_read.fill(0.0);
                for &(allele, copies) in alleles {
                    for (sum, &likelihood) in per_read.iter_mut().zip(&linear[allele as usize]) {
                        *sum += f64::from(copies) * likelihood;
                    }
                }
                let sum = per_read.iter().fold(0.0, |sum, &v| sum + math.ops.log10(v));
                sum - (read_count as f64) * math.ops.log10(f64::from(ploidy)) + scale
            }
        };
        result.push(log10_likelihood);
    }
    math.ops.check()?;
    Ok(result)
}

fn rescaledNonLogLikelihoods(
    likelihoods: LikelihoodMatrix<'_>,
    math: &Log10Math<'_>,
    env: &mut JNIEnv<'_>,
) -> Result<(Vec<Vec<f64>>, f64), String> {
    let rows = likelihoods.rows();
    let mut maxima = vec![f64::NEG_INFINITY; likelihoods.evidenceCount() as usize];
    let fast = env
        .find_class("org/apache/commons/math3/util/FastMath")
        .map_err(|e| e.to_string())?;
    let fast = env.auto_local(fast);
    for &row in rows {
        for (max, &value) in maxima.iter_mut().zip(row) {
            *max = env
                .call_static_method(&*fast, "max", "(DD)D", &[(*max).into(), value.into()])
                .and_then(|v| v.d())
                .map_err(|e| e.to_string())?;
        }
    }
    let mut linear: Vec<Vec<_>> = rows
        .iter()
        .map(|row| {
            row.iter()
                .zip(&maxima)
                .map(|(value, max)| value - max)
                .collect()
        })
        .collect();
    let scale = maxima.iter().fold(0.0, |sum, v| sum + v);
    for row in &mut linear {
        for value in row {
            *value = math.ops.pow10(*value);
        }
    }
    Ok((linear, scale))
}
