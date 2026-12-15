//! The no-PL normalization inside HeterozygosityCalculator.doGenotypeCalculations.
#![allow(non_snake_case)]
use jni::{
    errors::{Error, Result},
    objects::{JClass, JObject},
    JNIEnv,
};

fn power(env: &mut JNIEnv, x: f64) -> Result<f64> {
    env.call_static_method("java/lang/Math", "pow", "(DD)D", &[10.0.into(), x.into()])?
        .d()
}

fn normalize(env: &mut JNIEnv, n: usize, hom_ref: f64, het: f64, hom_var: f64) -> Result<[f64; 6]> {
    let mut slots = [0.0; 6];
    let values = &mut slots[..n];
    for (cell, value) in values
        .iter_mut()
        .zip(crate::genotype_utils::diploidLikelihoods(
            hom_ref, het, hom_var,
        ))
    {
        *cell = value;
    }
    let mut largest = 0;
    for i in 1..n {
        if values[i] > values[largest] {
            largest = i;
        }
    }
    let max = values[largest];
    let mut sum = 1.0;
    for (i, &v) in values.iter().enumerate() {
        if i != largest {
            sum += power(env, v - max)?;
        }
    }
    let log_sum = max
        + if sum != 1.0 {
            env.call_static_method("java/lang/Math", "log10", "(D)D", &[sum.into()])?
                .d()?
        } else {
            0.0
        };
    for v in values {
        *v = power(env, *v - log_sum)?;
    }
    Ok(slots)
}

pub fn doGenotypeCalculations<'j>(
    env: &mut JNIEnv<'j>,
    class: &JClass,
    n: i32,
    hom_var: f64,
    het: f64,
    hom_ref: f64,
) -> Result<JObject<'j>> {
    let length = match n {
        2 => 3,
        3 => 6,
        _ => {
            env.throw_new(
                "java/lang/IllegalArgumentException",
                "Unsupported no-PL projection",
            )?;
            return Err(Error::JavaException);
        }
    };
    let values = normalize(env, length, hom_ref, het, hom_var)?;
    env.call_static_method(
        class,
        "output",
        "(IDDDDDD)[D",
        &[
            (length as i32).into(),
            values[0].into(),
            values[1].into(),
            values[2].into(),
            values[3].into(),
            values[4].into(),
            values[5].into(),
        ],
    )?
    .l()
}

/// Per-site counts in VariantContext allele order. The published overlay above
/// also supports a projection of the no-PL case supplied by its caller.
pub mod germline {
    use crate::{
        genotype_index_calculator::in_process::genotypeCount,
        genotype_utils::{
            approximateDiploidLikelihoods,
            germline::{isCalledAndDiploidWithLikelihoodsOrWithGQ, likelihood},
        },
        instance_method::invoke,
        math_utils::{normalizeLog10, pow10},
        reference_types::{Failure, HtsResult},
    };
    use jni::{
        objects::{JDoubleArray, JObject},
        JNIEnv,
    };

    pub struct HeterozygosityCalculator {
        sampleCount: i32,
        hetCounts: Vec<f64>,
        alleleCounts: Vec<f64>,
    }
    impl HeterozygosityCalculator {
        pub fn getSampleCount(&self) -> i32 {
            self.sampleCount
        }
        pub fn getHetCount(&self, alt: usize) -> f64 {
            self.hetCounts.get(alt).copied().unwrap_or_default()
        }
        pub fn getAlleleCount(&self, index: usize) -> f64 {
            self.alleleCounts.get(index).copied().unwrap_or_default()
        }
        pub fn doGenotypeCalculations(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Self> {
            let mut counts = Self {
                sampleCount: -1,
                hetCounts: Vec::new(),
                alleleCounts: Vec::new(),
            };
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let gs = env.auto_local(gs);
            if gs.is_null() || !invoke!(env, vc, "isVariant", "()Z", &[])?.z()? {
                return Ok(counts);
            }
            let n = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?;
            counts.sampleCount = 0;
            counts.hetCounts.resize(n as usize, 0.0);
            counts.alleleCounts.resize(n as usize, 0.0);
            let it = invoke!(env, &*gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            let it = env.auto_local(it);
            let mut pl_indices = Vec::new();
            let mut nPL = None;
            let mut normalized = Vec::new();
            while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(10, |env| -> HtsResult<()> {
                    let g = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    if !isCalledAndDiploidWithLikelihoodsOrWithGQ(env, &g)? {
                        return Ok(());
                    }
                    counts.sampleCount += 1;
                    // The vector is shared by all alternates of this diploid genotype.
                    let gl = if invoke!(env, &g, "hasLikelihoods", "()Z", &[])?.z()? {
                        invoke!(
                            env,
                            &g,
                            "getLikelihoods",
                            "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                            &[]
                        )?
                        .l()?
                    } else {
                        let width = match nPL {
                            Some(v) => v,
                            None => {
                                let v = genotypeCount(env, 2, n).map_err(|e| Failure(3, e))?;
                                nPL = Some(v);
                                v
                            }
                        };
                        approximateDiploidLikelihoods(env, &g, width)?
                    };
                    let raw =
                        JDoubleArray::from(invoke!(env, &gl, "getAsVector", "()[D", &[])?.l()?);
                    normalized.resize(env.get_array_length(&raw)? as usize, 0.0);
                    env.get_double_array_region(&raw, 0, &mut normalized)?;
                    normalizeLog10(env, &mut normalized)?;
                    for val in &mut normalized {
                        *val = pow10(env, *val)?;
                    }
                    // Use HTSJDK's PL ordering. Cache only indexes for this site,
                    // filling on first access to preserve the first failing index.
                    let mut pos = 0;
                    for alt in 1..n {
                        let a = alt as usize;
                        for i in 0..n {
                            if pos == pl_indices.len() {
                                let index = env
                                    .call_static_method(
                                        "htsjdk/variant/variantcontext/GenotypeLikelihoods",
                                        "calculatePLindex",
                                        "(II)I",
                                        &[i.min(alt).into(), i.max(alt).into()],
                                    )?
                                    .i()?;
                                pl_indices.push(index);
                            }
                            let p = likelihood(&normalized, pl_indices[pos])?;
                            pos += 1;
                            if i == alt {
                                counts.alleleCounts[a] += 2.0 * p;
                                continue;
                            }
                            counts.hetCounts[a] += p;
                            counts.alleleCounts[a] += p;
                            counts.alleleCounts[0] += p;
                        }
                        // Upstream adds ref/ref once per alternate, including multiallelic sites.
                        counts.alleleCounts[0] += 2.0 * likelihood(&normalized, 0)?;
                    }
                    Ok(())
                })?;
            }
            Ok(counts)
        }
    }
}
