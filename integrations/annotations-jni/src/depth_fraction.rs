use gatk_rs::{math_utils, min_allele_fraction_filter as fraction, n_ratio_filter as ratio};
use jni::{
    objects::{JClass, JIntArray},
    sys::jboolean,
    JNIEnv,
};

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_NRatioFilter_alternateDepth(
    env: JNIEnv,
    _class: JClass,
    depths: JIntArray,
) -> i32 {
    super::boundary(env, 0, |env| {
        // The caller retains the original null and empty array exceptions.
        // Read the reference depth after the sum, as the release does.
        let length = env.get_array_length(&depths)?;
        let mut buffer = [0; 64];
        let mut start = 0;
        let mut sum = 0;
        while start < length {
            let count = (length - start).min(buffer.len() as i32);
            let chunk = &mut buffer[..count as usize];
            env.get_int_array_region(&depths, start, chunk)?;
            sum += math_utils::sum_ints(chunk);
            start += count;
        }
        env.get_int_array_region(&depths, 0, &mut buffer[..1])?;
        Ok(ratio::alternateDepth(sum, buffer[0]))
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_NRatioFilter_ratioArtifact(
    _env: JNIEnv,
    _class: JClass,
    n_count: i32,
    alternate_depth: i32,
    maximum: f64,
) -> jboolean {
    ratio::isArtifact(n_count, alternate_depth, maximum).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_MinAlleleFractionFilter_acceptsGenotype(
    _env: JNIEnv,
    _class: JClass,
    is_tumor: jboolean,
    has_af: jboolean,
) -> jboolean {
    fraction::acceptsGenotype(has_af != 0, is_tumor != 0).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_MinAlleleFractionFilter_includesAllele(
    _env: JNIEnv,
    _class: JClass,
    equals_reference: jboolean,
) -> jboolean {
    fraction::includesAllele(equals_reference != 0).into()
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_tools_walkers_mutect_filtering_MinAlleleFractionFilter_fractionArtifact(
    _env: JNIEnv,
    _class: JClass,
    maximum_or_default: f64,
    minimum: f64,
) -> jboolean {
    fraction::areAllelesArtifacts(maximum_or_default, minimum).into()
}
