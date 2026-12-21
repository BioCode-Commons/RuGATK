//! Bindings to the release Commons Math.
//! Class references and method IDs are scoped to the caller's JVM frame.
use crate::reference_types::HtsResult;
use jni::{
    objects::{AutoLocal, JClass, JObject, JStaticMethodID, JString, JValue},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

pub struct ClusterMath<'a, 'j> {
    env: &'a mut JNIEnv<'j>,
    gamma: AutoLocal<'j, JClass<'j>>,
    digamma: JStaticMethodID,
    log_gamma: JStaticMethodID,
    beta: AutoLocal<'j, JClass<'j>>,
    log_beta: JStaticMethodID,
    combinations: AutoLocal<'j, JClass<'j>>,
    log_choose: JStaticMethodID,
}

impl<'a, 'j> ClusterMath<'a, 'j> {
    pub fn new(env: &'a mut JNIEnv<'j>) -> HtsResult<Self> {
        let class = env.find_class("org/apache/commons/math3/special/Gamma")?;
        let gamma = env.auto_local(class);
        let digamma = env.get_static_method_id(&*gamma, "digamma", "(D)D")?;
        let log_gamma = env.get_static_method_id(&*gamma, "logGamma", "(D)D")?;
        let class = env.find_class("org/apache/commons/math3/special/Beta")?;
        let beta = env.auto_local(class);
        let log_beta = env.get_static_method_id(&*beta, "logBeta", "(DD)D")?;
        let class = env.find_class("org/apache/commons/math3/util/CombinatoricsUtils")?;
        let combinations = env.auto_local(class);
        let log_choose =
            env.get_static_method_id(&*combinations, "binomialCoefficientLog", "(II)D")?;
        Ok(Self {
            env,
            gamma,
            digamma,
            log_gamma,
            beta,
            log_beta,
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

    pub(crate) fn log_beta(&mut self, a: f64, b: f64) -> HtsResult<f64> {
        // SAFETY: new binds Beta.logBeta(DD)D on this retained class.
        Ok(unsafe {
            self.env.call_static_method_unchecked(
                &*self.beta,
                self.log_beta,
                ReturnType::Primitive(Primitive::Double),
                &[jvalue { d: a }, jvalue { d: b }],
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

    pub(crate) fn format(&mut self, pattern: &str, values: &[f64]) -> HtsResult<String> {
        self.env.with_local_frame(10, |env| {
            let args =
                env.new_object_array(values.len() as i32, "java/lang/Object", JObject::null())?;
            for (i, &value) in values.iter().enumerate() {
                let boxed = env
                    .call_static_method(
                        "java/lang/Double",
                        "valueOf",
                        "(D)Ljava/lang/Double;",
                        &[value.into()],
                    )?
                    .l()?;
                env.set_object_array_element(&args, i as i32, boxed)?;
            }
            let pattern = env.new_string(pattern)?;
            let text: JString = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[JValue::Object(&pattern), JValue::Object(&args)],
                )?
                .l()?
                .into();
            let result: String = env.get_string(&text)?.into();
            Ok(result)
        })
    }
}

/// Commons Math handles the input array sizes and returns a fresh sum.
pub(crate) fn ebe_add<'j>(
    env: &mut JNIEnv<'j>,
    left: &jni::objects::JDoubleArray,
    right: &jni::objects::JDoubleArray,
) -> HtsResult<jni::objects::JDoubleArray<'j>> {
    Ok(env
        .call_static_method(
            "org/apache/commons/math3/util/MathArrays",
            "ebeAdd",
            "([D[D)[D",
            &[left.into(), right.into()],
        )?
        .l()?
        .into())
}
