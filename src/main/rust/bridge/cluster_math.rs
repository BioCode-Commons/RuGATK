//! Bindings to the release Commons Math.
//! Bindings belong to the current local frame or to one HC traversal.
use crate::reference_types::HtsResult;
#[cfg(feature = "jdk-math")]
use jni::objects::GlobalRef;
use jni::{
    objects::{AutoLocal, JClass, JObject, JStaticMethodID, JString, JValue},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

// The active-region evaluator outlives many local frames. Its class owners
// keep the exact IDs resolved by new() valid only during that traversal.
#[cfg(feature = "jdk-math")]
pub(crate) struct TraversalMethods {
    gamma: GlobalRef,
    digamma: JStaticMethodID,
    log_gamma: JStaticMethodID,
    beta: GlobalRef,
    log_beta: JStaticMethodID,
    combinations: GlobalRef,
    log_choose: JStaticMethodID,
}

enum BoundClass<'a> {
    Local(AutoLocal<'a, JClass<'a>>),
    #[cfg(feature = "jdk-math")]
    Traversal(&'a GlobalRef),
}

impl BoundClass<'_> {
    fn class(&self) -> &JClass<'_> {
        match self {
            Self::Local(local) => local,
            #[cfg(feature = "jdk-math")]
            Self::Traversal(owner) => owner.as_obj().into(),
        }
    }
}

pub struct ClusterMath<'a, 'j> {
    env: &'a mut JNIEnv<'j>,
    gamma: BoundClass<'a>,
    digamma: JStaticMethodID,
    log_gamma: JStaticMethodID,
    beta: BoundClass<'a>,
    log_beta: JStaticMethodID,
    combinations: BoundClass<'a>,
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
            gamma: BoundClass::Local(gamma),
            digamma,
            log_gamma,
            beta: BoundClass::Local(beta),
            log_beta,
            combinations: BoundClass::Local(combinations),
            log_choose,
        })
    }

    #[cfg(feature = "jdk-math")]
    pub(crate) fn for_traversal(
        env: &'a mut JNIEnv<'j>,
        methods: &'a mut Option<TraversalMethods>,
    ) -> HtsResult<Self> {
        if let Some(ids) = methods {
            return Ok(Self {
                env,
                gamma: BoundClass::Traversal(&ids.gamma),
                digamma: ids.digamma,
                log_gamma: ids.log_gamma,
                beta: BoundClass::Traversal(&ids.beta),
                log_beta: ids.log_beta,
                combinations: BoundClass::Traversal(&ids.combinations),
                log_choose: ids.log_choose,
            });
        }
        // Resolve in the original order only at the first non-empty locus.
        let first = Self::new(env)?;
        *methods = Some(TraversalMethods {
            gamma: first.env.new_global_ref(first.gamma.class())?,
            digamma: first.digamma,
            log_gamma: first.log_gamma,
            beta: first.env.new_global_ref(first.beta.class())?,
            log_beta: first.log_beta,
            combinations: first.env.new_global_ref(first.combinations.class())?,
            log_choose: first.log_choose,
        });
        Ok(first)
    }

    pub fn env(&mut self) -> &mut JNIEnv<'j> {
        self.env
    }

    pub(crate) fn digamma(&mut self, x: f64) -> HtsResult<f64> {
        // SAFETY: new binds Gamma.digamma(D)D on this retained class.
        Ok(unsafe {
            self.env.call_static_method_unchecked(
                self.gamma.class(),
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
                self.gamma.class(),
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
                self.beta.class(),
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
                self.combinations.class(),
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
