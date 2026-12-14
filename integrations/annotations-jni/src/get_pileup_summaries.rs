use gatk_rs::get_pileup_summaries::{alleleFrequencyInRange, onTraversalSuccess};
use jni::{objects::JClass, sys::jboolean, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_pileupFrequencyInRange(
    _env: JNIEnv,
    _class: JClass,
    minimum: f64,
    frequency: f64,
    maximum: f64,
) -> jboolean {
    alleleFrequencyInRange(minimum, frequency, maximum).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_pileupTraversalSuccess(
    _env: JNIEnv,
    _class: JClass,
    without: jboolean,
    with: jboolean,
) -> jboolean {
    onTraversalSuccess(without != 0, with != 0).into()
}

use jni::objects::JObject;
use jni::sys::jobject;
use gatk_rs::get_pileup_summaries as pileup;

macro_rules! requirement {
    ($symbol:ident, $requirement:path) => {
        #[no_mangle]
        pub extern "system" fn $symbol(_env: JNIEnv, _class: JClass, _tool: JObject) -> jboolean {
            $requirement().into()
        }
    };
}
requirement!(Java_org_rugatk_bindings_Annotations_pileupRequiresReads, pileup::requiresReads);
requirement!(Java_org_rugatk_bindings_Annotations_pileupRequiresReference, pileup::requiresReference);
requirement!(Java_org_rugatk_bindings_Annotations_pileupRequiresIntervals, pileup::requiresIntervals);
requirement!(Java_org_rugatk_bindings_Annotations_pileupRequiresFeatures, pileup::requiresFeatures);

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_pileupDefaultReadFilters(
    env: JNIEnv, _class: JClass, _tool: JObject,
) -> jobject {
    super::object_result(env, pileup::getDefaultReadFilters)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_samplesFromReadGroups<'j>(
    env: JNIEnv<'j>, _class: JClass, samples: JObject<'j>, groups: JObject<'j>,
) -> jobject {
    super::object_result(env, |env| gatk_rs::read_utils::getSamplesFromHeader(env, samples, groups))
}
