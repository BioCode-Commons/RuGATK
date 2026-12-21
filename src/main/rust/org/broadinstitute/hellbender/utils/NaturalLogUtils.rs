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

/// Bind the two JDK methods once for a training run. Keep the defining
/// class alive in this JNI frame and never share an ID across JVMs.
pub(crate) struct LogMethods<'j> {
    class: jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
    log: jni::objects::JStaticMethodID,
    exp: jni::objects::JStaticMethodID,
}
impl<'j> LogMethods<'j> {
    pub(crate) fn new(env: &mut JNIEnv<'j>) -> Result<Self> {
        let class = env.find_class("java/lang/Math")?;
        let class = env.auto_local(class);
        let log = env.get_static_method_id(&*class, "log", "(D)D")?;
        let exp = env.get_static_method_id(&*class, "exp", "(D)D")?;
        Ok(Self { class, log, exp })
    }
    pub(crate) fn apply(&self, env: &mut JNIEnv, name: &str, x: f64) -> Result<f64> {
        use jni::signature::{Primitive, ReturnType};
        let id = match name {
            "exp" => self.exp,
            "log" => self.log,
            _ => return unary(env, name, x),
        };
        // SAFETY: both IDs above resolve (D)D on the retained Math class.
        unsafe {
            env.call_static_method_unchecked(
                &*self.class,
                id,
                ReturnType::Primitive(Primitive::Double),
                &[jni::sys::jvalue { d: x }],
            )?
            .d()
        }
    }
}

/// In the natural-log variant the first maximum anchors the ordered sum.
pub fn logSumExp(env: &mut JNIEnv, logValues: &[f64]) -> crate::reference_types::HtsResult<f64> {
    logSumExpWith(logValues, |name, x| unary(env, name, x))
}
fn logSumExpWith(
    logValues: &[f64],
    mut apply: impl FnMut(&str, f64) -> Result<f64>,
) -> crate::reference_types::HtsResult<f64> {
    use crate::reference_types::Failure;
    if logValues.is_empty() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: array may not be empty".into(),
        ));
    }
    let mut maxElementIndex = 0;
    for i in 1..logValues.len() {
        if logValues[i] > logValues[maxElementIndex] {
            maxElementIndex = i;
        }
    }
    let maxValue = logValues[maxElementIndex];
    if maxValue == f64::NEG_INFINITY {
        return Ok(maxValue);
    }
    let mut sum = 1.0;
    for (i, &curVal) in logValues.iter().enumerate() {
        if i != maxElementIndex && curVal != f64::NEG_INFINITY {
            sum += apply("exp", curVal - maxValue)?;
        }
    }
    if !sum.is_finite() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: logValues must be non-infinite and non-NAN".into(),
        ));
    }
    Ok(maxValue + if sum != 1.0 { apply("log", sum)? } else { 0.0 })
}

/// In-place overload. The release subtracts every log sum before exponentiating.
pub fn normalizeLog(
    env: &mut JNIEnv,
    array: &mut [f64],
    takeLogOfOutput: bool,
) -> crate::reference_types::HtsResult<()> {
    normalizeLogWith(array, takeLogOfOutput, |name, x| unary(env, name, x))
}
pub(crate) fn normalizeLogWith(
    array: &mut [f64],
    takeLogOfOutput: bool,
    mut apply: impl FnMut(&str, f64) -> Result<f64>,
) -> crate::reference_types::HtsResult<()> {
    let logSum = logSumExpWith(array, &mut apply)?;
    for x in array.iter_mut() {
        *x -= logSum;
    }
    if !takeLogOfOutput {
        for x in array.iter_mut() {
            *x = apply("exp", *x)?;
        }
    }
    Ok(())
}

pub fn normalizeFromLogToLinearSpace(
    env: &mut JNIEnv,
    array: &mut [f64],
) -> crate::reference_types::HtsResult<()> {
    normalizeLog(env, array, false)
}

pub fn qualToLogErrorProb(env: &mut JNIEnv, qual: i8) -> Result<f64> {
    static FACTOR: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    if FACTOR.get().is_none() {
        let _ = FACTOR.set(-unary(env, "log", 10.0)? / 10.0);
    }
    Ok(qual as u8 as f64 * *FACTOR.get().expect("initialized PHRED factor"))
}
pub fn qualToLogProb(env: &mut JNIEnv, qual: i8) -> Result<f64> {
    static VALUES: [std::sync::OnceLock<f64>; 255] = [const { std::sync::OnceLock::new() }; 255];
    let Some(entry) = VALUES.get(qual as u8 as usize) else {
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            "Index 255 out of bounds for length 255",
        )?;
        return Err(jni::errors::Error::JavaException);
    };
    if let Some(value) = entry.get() {
        return Ok(*value);
    }
    let error = qualToLogErrorProb(env, qual)?;
    let result = log1mexp(env, error)?;
    let _ = entry.set(result);
    Ok(result)
}
