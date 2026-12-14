//! JNI boundaries for the GATK INFO annotations implemented in Rust.
use jni::{
    errors::Result,
    objects::{JClass, JObject, JObjectArray},
    sys::jobject,
    JNIEnv,
};
use std::panic::{catch_unwind, AssertUnwindSafe};

mod data;

fn boundary<'j, R>(
    mut env: JNIEnv<'j>,
    fallback: R,
    call: impl FnOnce(&mut JNIEnv<'j>) -> Result<R>,
) -> R {
    let error = match catch_unwind(AssertUnwindSafe(|| call(&mut env))) {
        Ok(Ok(value)) => return value,
        Ok(Err(error)) => error.to_string(),
        Err(_) => "Rust annotation panicked".to_owned(),
    };
    if matches!(env.exception_check(), Ok(false)) {
        let _ = env.throw_new("java/lang/IllegalStateException", error);
    }
    fallback
}

fn object_result<'j>(
    env: JNIEnv<'j>,
    call: impl FnOnce(&mut JNIEnv<'j>) -> Result<JObject<'j>>,
) -> jobject {
    boundary(env, std::ptr::null_mut(), |env| {
        call(env).map(JObject::into_raw)
    })
}

macro_rules! annotation {
    ($name:ident, $implementation:path) => {
        #[no_mangle]
        pub extern "system" fn $name<'j>(
            env: JNIEnv<'j>,
            _class: JClass,
            _annotation: JObject,
            _reference: JObject,
            variant: JObject<'j>,
            _likelihoods: JObject,
        ) -> jobject {
            object_result(env, |env| $implementation(env, &variant))
        }
    };
}

annotation!(
    Java_org_broadinstitute_hellbender_rust_Annotations_chromosomeCounts,
    gatk_rs::chromosome_counts::annotate
);
annotation!(
    Java_org_broadinstitute_hellbender_rust_Annotations_sampleList,
    gatk_rs::annotation_sample_list::annotate
);
annotation!(
    Java_org_broadinstitute_hellbender_rust_Annotations_genotypeSummaries,
    gatk_rs::genotype_summaries::annotate
);

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_chromosomeCountKeys<
    'j,
>(
    env: JNIEnv<'j>,
    _class: JClass,
    _annotation: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        let class = "org/broadinstitute/hellbender/tools/walkers/annotator/ChromosomeCounts";
        let keys = env
            .get_static_field(class, "keyNames", "[Ljava/lang/String;")?
            .l()?;
        gatk_rs::chromosome_counts::getKeyNames(env, &JObjectArray::from(keys))
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_sampleListKeys(
    env: JNIEnv,
    _class: JClass,
    _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::annotation_sample_list::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_genotypeSummaryKeys(
    env: JNIEnv,
    _class: JClass,
    _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::genotype_summaries::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_rawGtCombine<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    annotation: JObject<'j>,
    _alleles: JObject,
    items: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::raw_gt_count::combineRawData(env, &annotation, &items)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_mappingQualityRankSumElement<'j>(
    env: JNIEnv<'j>, _class: JClass, _annotation: JObject, read: JObject<'j>, variant: JObject,
) -> jobject {
    object_result(env, |env| gatk_rs::mapping_quality_rank_sum_test::getElementForRead(env, &read, &variant))
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_mappingQualityRankSumKeys<'j>(
    env: JNIEnv<'j>, _class: JClass, _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::mapping_quality_rank_sum_test::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_asDataInit(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::initializeAttributeMap(env, &this)?;
        Ok(JObject::null())
    });
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_asDataRefStatus(
    _env: JNIEnv,
    _class: JClass,
    count: i64,
) -> i32 {
    gatk_rs::allele_specific_annotation_data::checkRefAlleles(count)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_asDataAlleles(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::getAlleles(env, &this)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_asDataRef(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::getRefAllele(env, &this)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_asDataSetMap(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
    map: JObject,
) {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::setAttributeMap(env, &this, &map)?;
        Ok(JObject::null())
    });
}
