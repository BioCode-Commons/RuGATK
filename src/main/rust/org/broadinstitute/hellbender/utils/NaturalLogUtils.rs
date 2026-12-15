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
