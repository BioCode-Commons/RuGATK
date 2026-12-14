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
