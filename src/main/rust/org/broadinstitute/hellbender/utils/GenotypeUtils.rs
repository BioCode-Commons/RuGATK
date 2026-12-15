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
    use crate::instance_method::invoke;
    Ok(!invoke!(env, g, "isNonInformative", "()Z", &[])?.z()?
        || (invoke!(env, g, "hasGQ", "()Z", &[])?.z()?
            && invoke!(env, g, "getGQ", "()I", &[])?.i()? > 0))
}
