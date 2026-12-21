//! Fields supplied to the annotator from the original read by haplotype matrix.
#![allow(non_snake_case)]

use crate::{
    annotation_values::{array_list, put, string_key},
    gatk_vcf_constants::{HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY},
};
use jni::{errors::Result, objects::JObject, JNIEnv};

/// Count the assembled haplotypes before marginalizing the likelihoods.
/// An explicit -A HaplotypeFilteringAnnotation also works with filtering off.
#[derive(Clone, Copy)]
pub struct HaplotypeFilteringAnnotation {
    pub haplotypesBeforeFiltering: i32,
    pub filteredHaplotypeCount: i32,
}

const KEYS: [&str; 2] = [HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY];

pub fn getKeyNames<'j>(env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
    let array = env.new_object_array(2, "java/lang/String", JObject::null())?;
    for (i, name) in KEYS.iter().enumerate() {
        let key = string_key(env, name)?;
        env.set_object_array_element(&array, i as i32, key)?;
    }
    array_list(env, &array)
}

impl HaplotypeFilteringAnnotation {
    pub fn annotate<'j>(&self, env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
        env.with_local_frame_returning_local(12, |env| {
            let result = env.new_object("java/util/HashMap", "()V", &[])?;
            let counts = [self.haplotypesBeforeFiltering, self.filteredHaplotypeCount];
            for (key, value) in KEYS.into_iter().zip(counts) {
                let integer = env.call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[value.into()],
                )?.l()?;
                put(env, &result, key, &integer)?;
            }
            Ok(result)
        })
    }
}
