//! NaturalLogUtils for the genotyping engine. Resolve transcendental
//! operations in the same JDK as the caller.
#![allow(non_snake_case)]
use jni::{errors::Result, JNIEnv};
pub(crate) fn unary(env: &mut JNIEnv, name: &str, a: f64) -> Result<f64> {
    env.call_static_method("java/lang/Math", name, "(D)D", &[a.into()])?
        .d()
}
pub fn log1mexp(env: &mut JNIEnv, a: f64) -> Result<f64> {
    if a > 0.0 {
        return Ok(f64::NAN);
    }
    if a == 0.0 {
        return Ok(f64::NEG_INFINITY);
    }
    static THRESHOLD: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    if THRESHOLD.get().is_none() {
        let _ = THRESHOLD.set(unary(env, "log", 0.5)?);
    }
    if a < *THRESHOLD.get().expect("initialized log(0.5)") {
        let x = unary(env, "exp", a)?;
        unary(env, "log1p", -x)
    } else {
        let x = unary(env, "expm1", a)?;
        unary(env, "log", -x)
    }
}
