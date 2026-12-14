use super::boundary;
use gatk_rs::mann_whitney_u;
use jni::{
    objects::{JClass, JObject},
    JNIEnv,
};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mwZ(
    env: JNIEnv,
    _class: JClass,
    _this: JObject,
    u: f64,
    n1: i32,
    n2: i32,
    ties: f64,
    side: JObject,
) -> f64 {
    boundary(env, 0.0, |env| {
        mann_whitney_u::calculateZ(env, u, n1, n2, ties, &side)
    })
}
