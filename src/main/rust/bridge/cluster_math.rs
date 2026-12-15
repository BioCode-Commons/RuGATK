//! Bindings to the release Commons Math.
//! Class references and method IDs are scoped to the caller's JVM frame.
use crate::reference_types::HtsResult;
use jni::{
    objects::{AutoLocal, JClass, JStaticMethodID},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

pub struct ClusterMath<'a, 'j> {
    env: &'a mut JNIEnv<'j>,
    gamma: AutoLocal<'j, JClass<'j>>,
    digamma: JStaticMethodID,
    log_gamma: JStaticMethodID,
    combinations: AutoLocal<'j, JClass<'j>>,
    log_choose: JStaticMethodID,
}

impl<'a, 'j> ClusterMath<'a, 'j> {
    pub fn new(env: &'a mut JNIEnv<'j>) -> HtsResult<Self> {
        let class = env.find_class("org/apache/commons/math3/special/Gamma")?;
        let gamma = env.auto_local(class);
        let digamma = env.get_static_method_id(&*gamma, "digamma", "(D)D")?;
        let log_gamma = env.get_static_method_id(&*gamma, "logGamma", "(D)D")?;
        let class = env.find_class("org/apache/commons/math3/util/CombinatoricsUtils")?;
        let combinations = env.auto_local(class);
        let log_choose =
            env.get_static_method_id(&*combinations, "binomialCoefficientLog", "(II)D")?;
        Ok(Self {
            env,
            gamma,
            digamma,
            log_gamma,
            combinations,
            log_choose,
        })
    }

    pub fn env(&mut self) -> &mut JNIEnv<'j> {
        self.env
    }

    pub(crate) fn digamma(&mut self, x: f64) -> HtsResult<f64> {
        // SAFETY: new binds Gamma.digamma(D)D on this retained class.
        Ok(unsafe {
            self.env.call_static_method_unchecked(
                &*self.gamma,
                self.digamma,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }],
            )?
        }
        .d()?)
    }

    pub(crate) fn log_gamma(&mut self, x: f64) -> HtsResult<f64> {
        // SAFETY: new binds Gamma.logGamma(D)D on this retained class.
        Ok(unsafe {
            self.env.call_static_method_unchecked(
                &*self.gamma,
                self.log_gamma,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: x }],
            )?
        }
        .d()?)
    }

    pub(crate) fn log_choose(&mut self, n: i32, k: i32) -> HtsResult<f64> {
        // SAFETY: new binds CombinatoricsUtils.binomialCoefficientLog(II)D on this retained class.
        Ok(unsafe {
            self.env.call_static_method_unchecked(
                &*self.combinations,
                self.log_choose,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { i: n }, jvalue { i: k }],
            )?
        }
        .d()?)
    }
}
