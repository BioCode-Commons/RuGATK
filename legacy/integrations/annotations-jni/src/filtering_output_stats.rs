use gatk_rs::filtering_output_stats;
use jni::{objects::{JClass, JObject}, sys::jboolean, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_filteringStatsIsFiltered(
    _env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64,
) -> jboolean {
    filtering_output_stats::isFiltered(probability, threshold).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_filteringStatsAttributesFalseNegative(
    _env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64,
) -> jboolean {
    filtering_output_stats::attributesFalseNegative(probability, threshold).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_filteringStatsRecordCall(
    env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64, stats: JObject, owner: JClass,
) {
    super::boundary(env, (), |env| filtering_output_stats::recordCall(env, &stats, &owner, probability, threshold))
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_FilteringOutputStats_filteringStatsIsFiltered(
    _env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64,
) -> jboolean {
    filtering_output_stats::isFiltered(probability, threshold).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_FilteringOutputStats_filteringStatsAttributesFalseNegative(
    _env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64,
) -> jboolean {
    filtering_output_stats::attributesFalseNegative(probability, threshold).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_FilteringOutputStats_filteringStatsRecordCall(
    env: JNIEnv, _bridge: JClass, probability: f64, threshold: f64, stats: JObject, owner: JClass,
) {
    super::boundary(env, (), |env| filtering_output_stats::recordCall(env, &stats, &owner, probability, threshold))
}
