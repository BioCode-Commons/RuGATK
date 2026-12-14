use gatk_rs::threshold_calculator::{self as threshold, Counts};
use jni::{
    objects::{JClass, JObject},
    JNIEnv,
};

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ThresholdCalculator_thresholdComplement(
    _env: JNIEnv,
    _class: JClass,
    probability: f64,
) -> f64 {
    threshold::complement(probability)
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ThresholdCalculator_thresholdFdr(
    env: JNIEnv,
    _class: JClass,
    posteriors: JObject,
    fpr: f64,
    size: i32,
) -> f64 {
    super::boundary(env, 0.0, |env| {
        threshold::calculateThresholdBasedOnFalseDiscoveryRate(env, &posteriors, fpr, size)
    })
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ThresholdCalculator_thresholdOptimal<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    posteriors: JObject<'j>,
    beta: f64,
    tp: JObject<'j>,
    fp: JObject<'j>,
    fn_: JObject<'j>,
    size: i32,
) -> f64 {
    let counts = Counts {
        truePositives: tp,
        falsePositives: fp,
        falseNegatives: fn_,
    };
    super::boundary(env, 0.0, |env| {
        threshold::calculateThresholdBasedOnOptimalFScore(env, &posteriors, beta, counts, size)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ThresholdCalculator_thresholdLearn(
    env: JNIEnv,
    _class: JClass,
    strategy: i32,
    calculator: JObject,
) {
    super::boundary(env, (), |env| {
        threshold::relearnThresholdAndClearAcumulatedProbabilities(env, strategy, &calculator)
    })
}
