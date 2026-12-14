//! JNI signatures matching the original ReducibleAnnotationData API.
use super::{boundary, object_result};
use gatk_rs::reducible_annotation_data as data;
use jni::{
    objects::{JClass, JObject},
    sys::{jboolean, jobject},
    JNIEnv,
};

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataInitialize<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    this: JObject<'j>,
    _raw: JObject<'j>,
) {
    boundary(env, (), |env| {
        data::run(env, "<init>", "dataInitialize", 21, |env| {
            data::initialize(env, &this)
        })
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataRaw<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    this: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        data::run(env, "getRawData", "dataRaw", 29, |env| {
            data::getRawData(env, &this)
        })
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataSetMap<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    this: JObject<'j>,
    map: JObject<'j>,
) {
    boundary(env, (), |env| {
        data::run(env, "setAttributeMap", "dataSetMap", 73, |env| {
            data::setAttributeMap(env, &this, &map)
        })
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataMap<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    this: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        data::run(env, "getAttributeMap", "dataMap", 79, |env| {
            data::getAttributeMap(env, &this)
        })
    })
}

macro_rules! attribute_receiver {
    ($function:ident, $method:literal, $binding:literal, $line:literal, $map_method:literal) => {
        #[no_mangle]
        pub extern "system" fn $function<'j>(
            env: JNIEnv<'j>,
            _class: JClass,
            this: JObject<'j>,
        ) -> jobject {
            object_result(env, |env| {
                data::run(env, $method, $binding, $line, |env| {
                    data::map_for(env, &this, $map_method)
                })
            })
        }
    };
}
attribute_receiver!(
    Java_org_broadinstitute_hellbender_rust_Annotations_dataAlleles,
    "getAlleles",
    "dataAlleles",
    37,
    "keySet()"
);
attribute_receiver!(
    Java_org_broadinstitute_hellbender_rust_Annotations_dataHas,
    "hasAttribute",
    "dataHas",
    47,
    "containsKey(Object)"
);
attribute_receiver!(
    Java_org_broadinstitute_hellbender_rust_Annotations_dataGet,
    "getAttribute",
    "dataGet",
    56,
    "get(Object)"
);
attribute_receiver!(
    Java_org_broadinstitute_hellbender_rust_Annotations_dataPut,
    "putAttribute",
    "dataPut",
    65,
    "put(Object, Object)"
);

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataValidateReference(
    _env: JNIEnv,
    _class: JClass,
    reference: jboolean,
    found: jboolean,
) -> i32 {
    data::validateAllelesList(reference != 0, found != 0)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_rust_Annotations_dataValidateFinished(
    _env: JNIEnv,
    _class: JClass,
    state: i32,
) -> jboolean {
    u8::from(data::validationFinished(state))
}
