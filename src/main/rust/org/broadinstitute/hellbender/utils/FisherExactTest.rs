//! Integer support and two-sided tail selection of GATK's Fisher exact test.
#![allow(non_snake_case)]

pub fn support(m: i32, n: i32, k: i32) -> (i32, i32) {
    (k.wrapping_sub(n).max(0), k.min(m))
}

/// Compact the original Apache Commons Math log probabilities in encounter order.
/// IndexRange.mapToDouble allocates this array for this invocation alone.
pub fn twoSidedPValue(logds: &mut [f64], observed: f64, log10_e: f64) -> usize {
    const REL_ERR: f64 = 1.0 - 10e-7;
    let threshold = observed * REL_ERR;
    let mut count = 0;
    for i in 0..logds.len() {
        let value = logds[i];
        if value <= threshold {
            logds[count] = crate::math_utils::logToLog10(value, log10_e);
            count += 1;
        }
    }
    count
}

use crate::{
    instance_method::invoke,
    math_utils::{log10SumLog10, pow10},
    natural_log_utils::unary,
};
use jni::{
    errors::{Error, Result},
    objects::JObject,
    JNIEnv,
};

/// The fixed shape enforces the original 2x2 precondition.
pub fn twoSidedPValueForTable(env: &mut JNIEnv, x: [i32; 4]) -> Result<f64> {
    let m = x[0].wrapping_add(x[1]);
    let n = x[2].wrapping_add(x[3]);
    let k = x[0].wrapping_add(x[2]);
    let (lo, hi) = support(m, n, k);
    if lo > hi.wrapping_add(1) {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "the range size cannot be negative",
        )?;
        return Err(Error::JavaException);
    }
    if hi <= lo {
        return Ok(1.0);
    }
    let dist = env.new_object(
        "org/apache/commons/math3/distribution/HypergeometricDistribution",
        "(Lorg/apache/commons/math3/random/RandomGenerator;III)V",
        &[
            (&JObject::null()).into(),
            m.wrapping_add(n).into(),
            m.into(),
            k.into(),
        ],
    )?;
    let dist = env.auto_local(dist);
    let mut logds = Vec::with_capacity((hi - lo + 1) as usize);
    for i in lo..=hi {
        logds.push(invoke!(env, &*dist, "logProbability", "(I)D", &[i.into()])?.d()?);
    }
    let idx = x[0].wrapping_sub(lo);
    let Some(&observed) = logds.get(idx as usize) else {
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            format!("Index {idx} out of bounds for length {}", logds.len()),
        )?;
        return Err(Error::JavaException);
    };
    let len = twoSidedPValue(
        &mut logds,
        observed,
        unary(env, "log10", std::f64::consts::E)?,
    );
    let log10 = log10SumLog10(env, &logds[..len])?;
    let p = pow10(env, log10)?;
    Ok(if p > 1.0 { 1.0 } else { p })
}
