//! GATK 4.7.0.0 Mann–Whitney normal-approximation Z score.
#![allow(non_snake_case)]

use jni::{errors::Result, objects::JObject, JNIEnv};

const TEST_TYPE: &str = "org/broadinstitute/hellbender/utils/MannWhitneyU$TestType";
const TEST_TYPE_SIGNATURE: &str = "Lorg/broadinstitute/hellbender/utils/MannWhitneyU$TestType;";

fn is_side(env: &mut JNIEnv, side: &JObject, name: &str) -> Result<bool> {
    let constant = env
        .get_static_field(TEST_TYPE, name, TEST_TYPE_SIGNATURE)?
        .l()?;
    env.is_same_object(side, &constant)
}

pub fn calculateZ(
    env: &mut JNIEnv,
    u: f64,
    n1: i32,
    n2: i32,
    nties: f64,
    side: &JObject,
) -> Result<f64> {
    let product = f64::from(n1.wrapping_mul(n2));
    let m = product / 2.0;
    let mut correction = if is_side(env, side, "TWO_SIDED")? {
        if u - m >= 0.0 {
            0.5
        } else {
            -0.5
        }
    } else if is_side(env, side, "FIRST_DOMINATES")? {
        -0.5
    } else {
        0.5
    };
    if nties == 0.0 {
        correction = 0.0;
    }
    let n = n1.wrapping_add(n2);
    let divisor = n.wrapping_mul(n.wrapping_sub(1));
    let variance = (product / 12.0) * (f64::from(n.wrapping_add(1)) - nties / f64::from(divisor));
    let sigma = env
        .call_static_method("java/lang/Math", "sqrt", "(D)D", &[variance.into()])?
        .d()?;
    Ok((u - m - correction) / sigma)
}
