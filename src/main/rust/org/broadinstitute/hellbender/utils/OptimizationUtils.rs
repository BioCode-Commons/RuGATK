//! GATK's explicit-tolerance univariate maximizer uses the pinned Commons Math BrentOptimizer.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::JNIEnv;
pub(crate) fn max(
    env: &mut JNIEnv,
    min: f64,
    max: f64,
    guess: f64,
    relativeTolerance: f64,
    absoluteTolerance: f64,
    maxEvaluations: i32,
) -> HtsResult<(f64, f64)> {
    max_with_objective(env, "org/rugatk/bindings/ContaminationBindings$Objective", min, max, guess,
                       relativeTolerance, absoluteTolerance, maxEvaluations)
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
