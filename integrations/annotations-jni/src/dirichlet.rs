use gatk_rs::dirichlet;
use jni::{objects::JClass, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_dirichletMean(
    _env: JNIEnv,
    _class: JClass,
    alpha: f64,
    sum: f64,
) -> f64 {
    dirichlet::meanWeights(alpha, sum)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_dirichletLogWeight(
    _env: JNIEnv,
    _class: JClass,
    digamma_alpha: f64,
    digamma_sum: f64,
) -> f64 {
    dirichlet::effectiveLogMultinomialWeights(digamma_alpha, digamma_sum)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_dirichletLog10Weight(
    _env: JNIEnv,
    _class: JClass,
    digamma_alpha: f64,
    digamma_sum: f64,
    log10_e: f64,
) -> f64 {
    dirichlet::effectiveLog10MultinomialWeights(digamma_alpha, digamma_sum, log10_e)
}
