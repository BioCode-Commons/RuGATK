//! GATK's explicit-tolerance univariate maximizer uses the pinned Commons Math BrentOptimizer.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::JNIEnv;

pub(crate) const CONTAMINATION_LIKELIHOOD: &str =
    "org/biocodecommons/rugatk/bridge/ContaminationLikelihood";

extern "system" fn value(mut env: JNIEnv, _this: jni::objects::JObject, x: f64) -> f64 {
    let message = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::contamination_model::evaluate(&mut env, x)
    })) {
        Ok(Ok(v)) => return v,
        Ok(Err(e)) => e,
        Err(_) => "Failed to evaluate contamination likelihood".into(),
    };
    if !env.exception_check().unwrap_or(true) {
        let _ = env.throw_new("java/lang/IllegalStateException", message);
    }
    f64::NAN
}
pub(crate) fn install_contamination_objective(env: &mut JNIEnv) -> HtsResult<()> {
    env.with_local_frame(10, install)
}

fn install(env: &mut JNIEnv) -> HtsResult<()> {
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let _guard = env.lock_obj(&loader)?;
    let name = env.new_string(CONTAMINATION_LIKELIHOOD.replace('/', "."))?;
    match env.call_method(
        &loader,
        "loadClass",
        "(Ljava/lang/String;)Ljava/lang/Class;",
        &[(&name).into()],
    ) {
        Ok(_) => return Ok(()),
        Err(e) => {
            if crate::reference_types::exception_if(env, "java/lang/ClassNotFoundException")?
                .is_none()
            {
                return Err(e.into());
            }
        }
    }
    let class = env.define_class(
        CONTAMINATION_LIKELIHOOD,
        &loader,
        include_bytes!(concat!(env!("OUT_DIR"), "/ContaminationLikelihood.class")),
    )?;
    env.register_native_methods(
        class,
        &[jni::NativeMethod {
            name: "value".into(),
            sig: "(D)D".into(),
            fn_ptr: value as *mut std::ffi::c_void,
        }],
    )?;
    Ok(())
}

pub(crate) fn max(
    env: &mut JNIEnv,
    min: f64,
    max: f64,
    guess: f64,
    relativeTolerance: f64,
    absoluteTolerance: f64,
    maxEvaluations: i32,
) -> HtsResult<(f64, f64)> {
    max_with_objective(
        env,
        CONTAMINATION_LIKELIHOOD,
        min,
        max,
        guess,
        relativeTolerance,
        absoluteTolerance,
        maxEvaluations,
    )
}
#[allow(clippy::too_many_arguments)]
pub(crate) fn max_with_objective(
    env: &mut JNIEnv,
    class: &str,
    min: f64,
    max: f64,
    guess: f64,
    relativeTolerance: f64,
    absoluteTolerance: f64,
    maxEvaluations: i32,
) -> HtsResult<(f64, f64)> {
    env.with_local_frame(32, |env| {
        let optimizer = env.new_object(
            "org/apache/commons/math3/optim/univariate/BrentOptimizer", "(DD)V",
            &[relativeTolerance.into(), absoluteTolerance.into()],
        )?;
        let interval = env.new_object(
            "org/apache/commons/math3/optim/univariate/SearchInterval", "(DDD)V",
            &[min.into(), max.into(), guess.into()],
        )?;
        let callback = env.new_object(
            class, "()V", &[],
        )?;
        let objective = env.new_object(
            "org/apache/commons/math3/optim/univariate/UnivariateObjectiveFunction",
            "(Lorg/apache/commons/math3/analysis/UnivariateFunction;)V", &[(&callback).into()],
        )?;
        let goal = env.get_static_field(
            "org/apache/commons/math3/optim/nonlinear/scalar/GoalType", "MAXIMIZE",
            "Lorg/apache/commons/math3/optim/nonlinear/scalar/GoalType;",
        )?.l()?;
        let limit = env.new_object("org/apache/commons/math3/optim/MaxEval", "(I)V", &[maxEvaluations.into()])?;
        let options = env.new_object_array(
            4, "org/apache/commons/math3/optim/OptimizationData", jni::objects::JObject::null(),
        )?;
        for (i, value) in [&objective, &goal, &interval, &limit].into_iter().enumerate() {
            env.set_object_array_element(&options, i as i32, value)?;
        }
        let result = env.call_method(
            optimizer, "optimize",
            "([Lorg/apache/commons/math3/optim/OptimizationData;)Lorg/apache/commons/math3/optim/univariate/UnivariatePointValuePair;",
            &[(&options).into()],
        )?.l()?;
        let point = env.call_method(&result, "getPoint", "()D", &[])?.d()?;
        let value = env.call_method(&result, "getValue", "()D", &[])?.d()?;
        Ok((point, value))
    })
}
