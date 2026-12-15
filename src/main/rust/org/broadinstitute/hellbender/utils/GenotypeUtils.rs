//! Count diploid likelihood contributions in their original encounter order.
//! HTSJDK virtual calls, including user-provided iterators, stay at their GATK caller sites.
#![allow(non_snake_case)]
use crate::genotype_counts::GenotypeCounts;
use jni::{
    errors::Result,
    objects::{JDoubleArray, JObject},
    JNIEnv,
};

const CAPACITY: usize = 256;
const HEADER: usize = 4;

/// A bounded primitive buffer contains the running triple, a length, and ordered contributions.
pub fn computeDiploidGenotypeCounts(
    env: &mut JNIEnv,
    buffer: &JDoubleArray,
) -> Result<GenotypeCounts> {
    let mut header = [0.0; HEADER];
    env.get_double_array_region(buffer, 0, &mut header)?;
    let [mut refs, mut hets, mut homs, length] = header;
    // The buffer is allocated and filled only by the release overlay.
    let length = length as usize;
    if length > CAPACITY {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "Invalid genotype contribution buffer",
        )?;
        return Err(jni::errors::Error::JavaException);
    }
    let mut values = [0.0; CAPACITY * 4];
    let values = &mut values[..length * 4];
    env.get_double_array_region(buffer, HEADER as i32, values)?;
    for row in values.as_chunks::<4>().0 {
        let (r, h, a) = (row[0], row[1], row[2]);
        match row[3] as i32 {
            0 => {
                refs += r;
                hets += h;
                homs += a;
            }
            1 => {
                refs += f64::from(crate::math_utils::fastRound(r));
                if r != h {
                    hets += f64::from(crate::math_utils::fastRound(h));
                }
                if a != h {
                    homs += f64::from(crate::math_utils::fastRound(a));
                }
            }
            2 => refs += 1.0,
            3 => {
                refs += 1.0 / 3.0;
                hets += 1.0 / 3.0;
                homs += 1.0 / 3.0;
            }
            4 => homs += 1.0,
            // GQ-only hom-ref genotypes have no hom-alt operation.
            5 => {
                refs += r;
                hets += h;
            }
            _ => {
                env.throw_new(
                    "java/lang/IllegalArgumentException",
                    "Invalid genotype contribution kind",
                )?;
                return Err(jni::errors::Error::JavaException);
            }
        }
    }
    Ok(GenotypeCounts::new(refs, hets, homs))
}

pub fn flush(env: &mut JNIEnv, buffer: &JDoubleArray) -> Result<()> {
    let result = computeDiploidGenotypeCounts(env, buffer)?;
    env.set_double_array_region(
        buffer,
        0,
        &[result.getRefs(), result.getHets(), result.getHoms(), 0.0],
    )
}

pub fn finish<'j>(env: &mut JNIEnv<'j>, buffer: &JDoubleArray) -> Result<JObject<'j>> {
    let result = computeDiploidGenotypeCounts(env, buffer)?;
    env.new_object(
        "org/broadinstitute/hellbender/utils/GenotypeCounts",
        "(DDD)V",
        &[
            result.getRefs().into(),
            result.getHets().into(),
            result.getHoms().into(),
        ],
    )
}

/// Diploid genotypes are enumerated as 00, 01, 11, 02, 12, 22, ...
pub(crate) fn diploidLikelihoods<T: Copy>(
    hom_ref: T,
    het: T,
    hom_var: T,
) -> impl Iterator<Item = T> {
    let (mut row, mut column) = (0usize, 0usize);
    std::iter::from_fn(move || {
        let value = match (row, column) {
            (0, 0) => hom_ref,
            (_, 0) => het,
            _ => hom_var,
        };
        if column == row {
            row += 1;
            column = 0;
        } else {
            column += 1;
        }
        Some(value)
    })
}

pub fn makeApproximateDiploidLog10LikelihoodsFromGQ(
    env: &mut JNIEnv,
    pls: &jni::objects::JIntArray,
    het_likelihood: i32,
    hom_var_likelihood: i32,
) -> Result<()> {
    let length = env.get_array_length(pls)? as usize;
    let mut values = diploidLikelihoods(0, het_likelihood, hom_var_likelihood);
    if length <= 6 {
        let mut small = [0; 6];
        for (cell, value) in small[..length].iter_mut().zip(values) {
            *cell = value;
        }
        return env.set_int_array_region(pls, 0, &small[..length]);
    }
    let mut chunk = [0; 512];
    let mut offset = 0;
    while offset < length {
        let used = (length - offset).min(chunk.len());
        for (cell, value) in chunk[..used].iter_mut().zip(&mut values) {
            *cell = value;
        }
        env.set_int_array_region(pls, offset as i32, &chunk[..used])?;
        offset += used;
    }
    Ok(())
}

pub fn shouldBeCalled(env: &mut JNIEnv, g: &JObject) -> Result<bool> {
    let view = crate::genotype_gvcfs_engine::GenotypeView::new(env, g)?;
    should_call_bound(env, &view)
}

pub(crate) fn should_call_bound(
    env: &mut JNIEnv,
    view: &crate::genotype_gvcfs_engine::GenotypeView,
) -> Result<bool> {
    use crate::instance_method::invoke;
    Ok(!view.non_informative(env)?
        || (invoke!(env, view.object(), "hasGQ", "()Z", &[])?.z()? && view.quality(env)? > 0))
}

pub fn genotypeIsUsableForAFCalculation(env: &mut JNIEnv, g: &JObject) -> Result<bool> {
    use crate::instance_method::invoke;
    Ok(invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()?
        || (invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
            && invoke!(env, g, "hasGQ", "()Z", &[])?.z()?
            && invoke!(env, g, "getPloidy", "()I", &[])?.i()? == 2))
}

pub(crate) fn approximateDiploidLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    g: &JObject,
    nPL: i32,
) -> Result<JObject<'j>> {
    use crate::instance_method::invoke;
    let het = invoke!(env, g, "getGQ", "()I", &[])?.i()?;
    let hom = invoke!(env, g, "getGQ", "()I", &[])?.i()?;
    static SCALE: std::sync::OnceLock<i32> = std::sync::OnceLock::new();
    if SCALE.get().is_none() {
        let v = 30_f64 / -10.0 / crate::natural_log_utils::unary(env, "log10", 0.5)?;
        let factor = env
            .call_static_method("java/lang/Math", "round", "(D)J", &[v.into()])?
            .j()? as i32;
        let _ = SCALE.set(factor);
    }
    let pls = env.new_int_array(nPL)?;
    let pls = env.auto_local(pls);
    makeApproximateDiploidLog10LikelihoodsFromGQ(
        env,
        &pls,
        het,
        hom.wrapping_mul(*SCALE.get().unwrap()),
    )?;
    env.call_static_method(
        "htsjdk/variant/variantcontext/GenotypeLikelihoods",
        "fromPLs",
        "([I)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
        &[(&*pls).into()],
    )?
    .l()
}

/// Native GenotypeUtils overloads for the germline INFO annotations. The
/// separate release overlay above receives already-decoded contributions.
pub mod germline {
    use super::{GenotypeCounts, JDoubleArray, JNIEnv, JObject};
    use crate::{
        instance_method::invoke,
        math_utils::{fastRound, normalizeLog10, pow10, sum},
        reference_types::{Failure, HtsResult},
    };
    use jni::objects::{JIntArray, JString};

    fn isDiploidWithLikelihoods(env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        Ok(invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()?
            && invoke!(env, g, "getPloidy", "()I", &[])?.i()? == 2)
    }
    pub(crate) fn isCalledAndDiploidWithLikelihoodsOrWithGQ(env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        Ok(invoke!(env, g, "isCalled", "()Z", &[])?.z()?
            && invoke!(env, g, "getPloidy", "()I", &[])?.i()? == 2
            && (invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()?
                || invoke!(env, g, "hasGQ", "()Z", &[])?.z()?))
    }

    /// As in the two calculate methods, ExcessHet counts called samples,
    /// while InbreedingCoeff additionally includes diploid no-calls with PL.
    pub(crate) fn sampleCount(
        env: &mut JNIEnv,
        genotypes: &JObject,
        includeUncalled: bool,
    ) -> HtsResult<i32> {
        let it = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        let mut n = 0;
        while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
            let g = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let g = env.auto_local(g);
            if isCalledAndDiploidWithLikelihoodsOrWithGQ(env, &g)?
                || (includeUncalled && isDiploidWithLikelihoods(env, &g)?)
            {
                n += 1;
            }
        }
        Ok(n)
    }

    pub(crate) fn likelihood(values: &[f64], index: i32) -> HtsResult<f64> {
        values.get(index as usize).copied().ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",values.len())))
    }

    /// None denotes a maximum-likelihood genotype with two nonreference alleles.
    fn biallelicLikelihoods(
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Option<[f64; 3]>> {
        let gl = invoke!(
            env,
            g,
            "getLikelihoods",
            "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
            &[]
        )?
        .l()?;
        let vector = JDoubleArray::from(invoke!(env, &gl, "getAsVector", "()[D", &[])?.l()?);
        let mut values = vec![0.; env.get_array_length(&vector)? as usize];
        env.get_double_array_region(&vector, 0, &mut values)?;
        normalizeLog10(env, &mut values)?;
        for x in &mut values {
            *x = pow10(env, *x)?;
        }
        let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        if invoke!(env, &alts, "size", "()I", &[])?.i()? <= 1 {
            return Ok(Some([
                likelihood(&values, 0)?,
                likelihood(&values, 1)?,
                likelihood(&values, 2)?,
            ]));
        }
        // HTSJDK returns a fresh vector. Reuse it for Picard's original maximum search.
        env.set_double_array_region(&vector, 0, &values)?;
        let max = env
            .call_static_method(
                "picard/util/MathUtil",
                "indexOfMax",
                "([D)I",
                &[(&vector).into()],
            )?
            .i()?;
        let pair=env.call_static_method("htsjdk/variant/variantcontext/GenotypeLikelihoods","getAllelePair","(I)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods$GenotypeLikelihoodsAllelePair;",&[max.into()])?.l()?;
        if env.get_field(&pair, "alleleIndex1", "I")?.i()? != 0
            && env.get_field(&pair, "alleleIndex2", "I")?.i()? != 0
        {
            return Ok(None);
        }
        let mut best = likelihood(&values, 1)?;
        let mut hom = 2;
        let it = invoke!(env, &alts, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let a = env.auto_local(a);
            let idx = JIntArray::from(
                invoke!(
                    env,
                    vc,
                    "getGLIndicesOfAlternateAllele",
                    "(Lhtsjdk/variant/variantcontext/Allele;)[I",
                    &[(&*a).into()]
                )?
                .l()?,
            );
            let idx = env.auto_local(idx);
            let mut indices = [0; 2];
            env.get_int_array_region(&*idx, 1, &mut indices)?;
            let p = likelihood(&values, indices[0])?;
            if p > best {
                best = p;
                hom = indices[1];
            }
        }
        let selected = [values[0], best, likelihood(&values, hom)?];
        let total = sum(&selected);
        if total.is_nan() || total < 0.0 {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Values in probability array sum to a negative number {total}")));
        }
        Ok(Some(selected.map(|x| x / total)))
    }

    pub fn computeDiploidGenotypeCounts(
        env: &mut JNIEnv,
        vc: &JObject,
        genotypes: &JObject,
        round: bool,
    ) -> HtsResult<GenotypeCounts> {
        if vc.is_null() || genotypes.is_null() {
            let arg = if vc.is_null() { "vc" } else { "genotypes" };
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {arg}"),
            ));
        }
        let mut refs = 0.;
        let mut hets = 0.;
        let mut homs = 0.;
        let it = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(20, |env| -> HtsResult<()> {
                let g = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                if !isDiploidWithLikelihoods(env, &g)?
                    && !isCalledAndDiploidWithLikelihoodsOrWithGQ(env, &g)?
                {
                    return Ok(());
                }
                if !invoke!(env, &g, "hasLikelihoods", "()Z", &[])?.z()? {
                    if !invoke!(env, &g, "isHomRef", "()Z", &[])?.z()? {
                        let s = JString::from(
                            invoke!(env, &g, "toString", "()Ljava/lang/String;", &[])?.l()?,
                        );
                        let s: String = env.get_string(&s)?.into();
                        return Err(Failure(
                            3,
                            format!(
                                "java.lang.IllegalStateException: Genotype has no likelihoods: {s}"
                            ),
                        ));
                    }
                    if round {
                        refs += 1.;
                    } else {
                        let q = invoke!(env, &g, "getGQ", "()I", &[])?.i()?;
                        if q == 0 {
                            refs += 1. / 3.;
                            hets += 1. / 3.;
                            homs += 1. / 3.;
                        } else {
                            let probability = 1.0 - pow10(env, f64::from(q) / -10.0)?;
                            refs += probability;
                            hets += 1.0 - probability;
                        }
                    }
                    return Ok(());
                }
                if let Some([r, h, a]) = biallelicLikelihoods(env, vc, &g)? {
                    if round {
                        refs += f64::from(fastRound(r));
                        if r != h {
                            hets += f64::from(fastRound(h));
                        }
                        if a != h {
                            homs += f64::from(fastRound(a));
                        }
                    } else {
                        refs += r;
                        hets += h;
                        homs += a;
                    }
                } else {
                    homs += 1.;
                }
                Ok(())
            })?;
        }
        Ok(GenotypeCounts::new(refs, hets, homs))
    }
}
