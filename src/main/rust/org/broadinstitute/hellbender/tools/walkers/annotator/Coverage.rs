//! GATK site-level coverage. The typed JVM entry retains Utils.nonNull, both
//! virtual evidenceCount calls, and String.format in the original caller frame.
#![allow(non_snake_case)]

use jni::{
    errors::Result,
    objects::{GlobalRef, JClass, JObject, JStaticMethodID},
    signature::ReturnType,
    sys::jvalue,
    JNIEnv,
};
use std::sync::OnceLock;

pub fn annotate(first_count: i32) -> bool {
    first_count != 0
}

struct Collections {
    class: GlobalRef,
    list: JStaticMethodID,
    map: JStaticMethodID,
}

fn collections(env: &mut JNIEnv) -> Result<&'static Collections> {
    static METHODS: OnceLock<Collections> = OnceLock::new();
    if let Some(ready) = METHODS.get() {
        return Ok(ready);
    }
    let class = env.find_class("java/util/Collections")?;
    let methods = Collections {
        class: env.new_global_ref(&class)?,
        list: env.get_static_method_id(
            &class,
            "singletonList",
            "(Ljava/lang/Object;)Ljava/util/List;",
        )?,
        map: env.get_static_method_id(
            &class,
            "singletonMap",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
        )?,
    };
    let _ = METHODS.set(methods);
    Ok(METHODS.get().expect("initialized Collections methods"))
}

pub fn getKeyNames<'j>(env: &mut JNIEnv<'j>, key: &JObject) -> Result<JObject<'j>> {
    let c = collections(env)?;
    let class: &JClass = c.class.as_obj().into();
    // The caller supplied the pinned "DP" constant; use JDK's fresh singleton list.
    unsafe {
        env.call_static_method_unchecked(
            class,
            c.list,
            ReturnType::Object,
            &[jvalue { l: key.as_raw() }],
        )?
        .l()
    }
}

pub fn result<'j>(env: &mut JNIEnv<'j>, key: &JObject, formatted: &JObject) -> Result<JObject<'j>> {
    let c = collections(env)?;
    let class: &JClass = c.class.as_obj().into();
    // Both arguments and the object result correspond to Collections.singletonMap.
    unsafe {
        env.call_static_method_unchecked(
            class,
            c.map,
            ReturnType::Object,
            &[
                jvalue { l: key.as_raw() },
                jvalue {
                    l: formatted.as_raw(),
                },
            ],
        )?
        .l()
    }
}

pub(crate) fn annotateWithoutLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    Ok(crate::annotation_values::empty_map(env)?)
}
