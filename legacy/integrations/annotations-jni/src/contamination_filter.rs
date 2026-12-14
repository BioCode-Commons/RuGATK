use gatk_rs::contamination_filter::{calculateAlleleLikelihoods, AlleleLikelihoodArrays};
use jni::{objects::{JClass, JDoubleArray}, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_contaminationLikelihoods<'j>(
    env: JNIEnv<'j>, _class: JClass, frequency: f64, total: i32, alternate: i32,
    contamination: f64, single_contaminant: JDoubleArray<'j>, many_contaminants: JDoubleArray<'j>,
    log_contaminant: JDoubleArray<'j>, log_odds: JDoubleArray<'j>, log_somatic: JDoubleArray<'j>, index: i32,
) {
    let arrays = AlleleLikelihoodArrays { single_contaminant, many_contaminants, log_contaminant, log_odds, log_somatic };
    super::boundary(env, (), |env| calculateAlleleLikelihoods(env, frequency, total, alternate, contamination, &arrays, index))
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ContaminationFilter_contaminationLikelihoods<'j>(
    env: JNIEnv<'j>, class: JClass, frequency: f64, total: i32, alternate: i32,
    contamination: f64, single_contaminant: JDoubleArray<'j>, many_contaminants: JDoubleArray<'j>,
    log_contaminant: JDoubleArray<'j>, log_odds: JDoubleArray<'j>, log_somatic: JDoubleArray<'j>, index: i32,
) {
    Java_org_rugatk_bindings_Annotations_contaminationLikelihoods(
        env, class, frequency, total, alternate, contamination, single_contaminant, many_contaminants,
        log_contaminant, log_odds, log_somatic, index,
    )
}
