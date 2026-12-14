use gatk_rs::{base_quality_filter, read_position_filter};
use jni::{objects::JClass, sys::jboolean, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_BaseQualityFilter_baseQualityArtifact(
    _env: JNIEnv,
    _class: JClass,
    quality: i32,
    minimum: f64,
) -> jboolean {
    base_quality_filter::areAllelesArtifacts(quality, minimum).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ReadPositionFilter_hasReadPosition(
    _env: JNIEnv,
    _class: JClass,
    position: i32,
) -> jboolean {
    read_position_filter::hasReadPosition(position).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ReadPositionFilter_readPositionArtifact(
    _env: JNIEnv,
    _class: JClass,
    position: i32,
    minimum: f64,
) -> jboolean {
    read_position_filter::areAllelesArtifacts(position, minimum).into()
}
