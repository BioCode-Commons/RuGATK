use gatk_rs::{clustered_events_filter, fragment_length_filter, multiallelic_filter};
use jni::{objects::JClass, sys::jboolean, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_FragmentLengthFilter_fragmentLengthArtifact(
    _env: JNIEnv, _class: JClass, alternate: i32, reference: i32, maximum: f64,
) -> jboolean {
    fragment_length_filter::isArtifact(alternate, reference, maximum).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_ClusteredEventsFilter_clusteredEventsArtifact(
    _env: JNIEnv, _class: JClass, haplotype: i32, haplotype_limit: i32, region: i32, region_limit: i32,
) -> jboolean {
    clustered_events_filter::isArtifact(haplotype, haplotype_limit, region, region_limit).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_MultiallelicFilter_multiallelicArtifact(
    _env: JNIEnv, _class: JClass, passing: i64, limit: i32,
) -> jboolean {
    multiallelic_filter::isArtifact(passing, limit).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_MultiallelicFilter_multiallelicLodPasses(
    _env: JNIEnv, _class: JClass, lod: f64,
) -> jboolean {
    multiallelic_filter::lodPasses(lod).into()
}
