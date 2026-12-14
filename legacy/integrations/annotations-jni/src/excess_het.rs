use super::boundary;
use gatk_rs::excess_het;
use jni::{
    objects::{JClass, JObject},
    sys::jobject,
    JNIEnv,
};
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessExact(
    env: JNIEnv,
    _class: JClass,
    h: i32,
    r: i32,
    a: i32,
) -> f64 {
    boundary(env, 0.0, |env| excess_het::right_probability(env, h, r, a))
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessGenotypeCount(
    _env: JNIEnv,
    _class: JClass,
    count: f64,
) -> i32 {
    excess_het::genotype_count(count)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessSampleCount(
    _env: JNIEnv,
    _class: JClass,
    count: i64,
) -> i32 {
    excess_het::sample_count(count)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessUseLimit(
    _env: JNIEnv,
    _class: JClass,
    p: f64,
) -> jni::sys::jboolean {
    excess_het::use_phred_limit(p).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessPhred(
    _env: JNIEnv,
    _class: JClass,
    log10_p: f64,
) -> f64 {
    excess_het::phred_score(log10_p)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessHasSamples(
    _env: JNIEnv,
    _class: JClass,
    n: i32,
) -> jni::sys::jboolean {
    excess_het::has_samples(n).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessRaw(
    _env: JNIEnv,
    _class: JClass,
    _this: JObject,
    _reference: JObject,
    _vc: JObject,
    _l: JObject,
) -> jobject {
    excess_het::annotateRawData().into_raw()
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_excessCombine(
    _env: JNIEnv,
    _class: JClass,
    _this: JObject,
    _alleles: JObject,
    _items: JObject,
) -> jobject {
    excess_het::combineRawData().into_raw()
}
