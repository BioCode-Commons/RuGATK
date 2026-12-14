//! Data and allele views used by GATK reducible annotations.
#![allow(non_snake_case)]
use crate::annotation_trace::null_error;
use crate::java_stack_trace::Site;
use jni::{
    errors::{Error, Result},
    objects::{JClass, JObject},
    signature::ReturnType,
    JNIEnv,
};

pub(crate) const CLASS: &str =
    "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/ReducibleAnnotationData";
const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.ReducibleAnnotationData";
const FILE: &str = "ReducibleAnnotationData.java";
const MAP: &str = "Ljava/util/Map;";
const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";

pub(crate) fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, FILE, line)
}

pub(crate) fn exact_class(env: &mut JNIEnv, object: &JObject, base: &JClass) -> Result<bool> {
    let actual = env.get_object_class(object)?;
    let actual = env.auto_local(actual);
    env.is_same_object(&actual, base)
}

fn field<'j>(
    env: &mut JNIEnv<'j>,
    data: &JObject,
    name: &str,
    signature: &str,
) -> Result<JObject<'j>> {
    // Resolve getfield on the declaring class even when the receiver hides the field.
    let id = env.get_field_id(CLASS, name, signature)?;
    env.get_field_unchecked(data, id, ReturnType::Object)?.l()
}
fn map<'j>(env: &mut JNIEnv<'j>, data: &JObject) -> Result<JObject<'j>> {
    field(env, data, "attributeMap", MAP)
}
pub fn map_for<'j>(env: &mut JNIEnv<'j>, data: &JObject, method: &str) -> Result<JObject<'j>> {
    let map = map(env, data)?;
    if map.is_null() {
        return null_error(
            env,
            &format!(
                "Cannot invoke \"java.util.Map.{method}\" because \"this.attributeMap\" is null"
            ),
        );
    }
    Ok(map)
}

/// The ABI constructor performs Object.<init> and the final rawData field write first.
pub fn initialize(env: &mut JNIEnv, data: &JObject) -> Result<()> {
    let attributes = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    setAttributeMap(env, data, &attributes)?;
    let key = env
        .get_static_field(ALLELE, "NO_CALL", "Lhtsjdk/variant/variantcontext/Allele;")?
        .l()?;
    // Invoke Map.put directly; the upstream constructor does not dispatch putAttribute.
    env.call_method(
        attributes,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&key).into(), (&JObject::null()).into()],
    )?;
    Ok(())
}

pub fn getRawData<'j>(env: &mut JNIEnv<'j>, data: &JObject) -> Result<JObject<'j>> {
    field(env, data, "rawData", "Ljava/lang/String;")
}

fn original_map(env: &mut JNIEnv, map: &JObject) -> Result<bool> {
    let standard = env.find_class("java/util/LinkedHashMap")?;
    exact_class(env, map, &standard)
}

pub fn getAttribute<'j>(
    env: &mut JNIEnv<'j>,
    data: &JObject,
    key: &JObject,
) -> Result<JObject<'j>> {
    let map = map_for(env, data, "get(Object)")?;
    if !original_map(env, &map)? {
        return env
            .call_method(
                data,
                "getAttribute",
                "(Lhtsjdk/variant/variantcontext/Allele;)Ljava/lang/Object;",
                &[key.into()],
            )?
            .l();
    }
    env.call_method(
        map,
        "get",
        "(Ljava/lang/Object;)Ljava/lang/Object;",
        &[key.into()],
    )?
    .l()
}

pub fn putAttribute(
    env: &mut JNIEnv,
    data: &JObject,
    key: &JObject,
    value: &JObject,
) -> Result<()> {
    let map = map_for(env, data, "put(Object, Object)")?;
    if !original_map(env, &map)? {
        return env
            .call_method(
                data,
                "putAttribute",
                "(Lhtsjdk/variant/variantcontext/Allele;Ljava/lang/Object;)V",
                &[key.into(), value.into()],
            )
            .map(|_| ());
    }
    env.call_method(
        map,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[key.into(), value.into()],
    )?;
    Ok(())
}

pub fn setAttributeMap(env: &mut JNIEnv, data: &JObject, attributes: &JObject) -> Result<()> {
    let id = env.get_field_id(CLASS, "attributeMap", MAP)?;
    env.set_field_unchecked(data, id, attributes.into())
}

pub fn getAttributeMap<'j>(env: &mut JNIEnv<'j>, data: &JObject) -> Result<JObject<'j>> {
    let map = map(env, data)?;
    env.call_static_method(
        "java/util/Collections",
        "unmodifiableMap",
        "(Ljava/util/Map;)Ljava/util/Map;",
        &[(&map).into()],
    )?
    .l()
}

/// Return the new reference-allele state; -1 selects the release duplicate-reference exception.
pub fn validateAllelesList(is_reference: bool, found_reference: bool) -> i32 {
    if is_reference && found_reference {
        -1
    } else {
        i32::from(is_reference || found_reference)
    }
}

/// Select the successful exit or the release missing-reference exception.
pub fn validationFinished(state: i32) -> bool {
    state != 0
}

pub fn run<'j, T>(
    env: &mut JNIEnv<'j>,
    method: &'static str,
    bridge: &'static str,
    line: i32,
    operation: impl FnOnce(&mut JNIEnv<'j>) -> Result<T>,
) -> Result<T> {
    let result = operation(env);
    if matches!(result, Err(Error::JavaException)) {
        crate::annotation_trace::restore(env, OWNER, method, bridge, false, |_| {
            vec![site(method, line)]
        });
    }
    result
}
