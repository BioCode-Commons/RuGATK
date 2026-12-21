//! VariantContext and Genotype overloads of VariantContextGetters.getAttributeAsDoubleArray.
#![allow(non_snake_case)]
use crate::java_stack_trace::{wrap_native_cause, AtJavaSite, Site, GATK_EXCEPTION};
use crate::reference_types::HtsResult;
const CLASS: &str = "org.broadinstitute.hellbender.utils.variant.VariantContextGetters";
fn site(method: &'static str, line: i32) -> Site {
    Site::new(CLASS, method, "VariantContextGetters.java", line)
}

use jni::{
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};

fn string_value<'j>(env: &mut JNIEnv<'j>, value: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/String",
            "valueOf",
            "(Ljava/lang/Object;)Ljava/lang/String;",
            &[value.into()],
        )?
        .l()?)
}
fn doubleConverter(env: &mut JNIEnv, key: &str, value: &JObject, missing: f64) -> HtsResult<f64> {
    if value.is_null() {
        return Ok(missing);
    }
    let s = JString::from(string_value(env, value)?);
    let key_value = env.get_string(&s)?;
    if key_value.to_bytes() == b"." {
        return Ok(missing);
    }
    match env.call_static_method(
        "java/lang/Double",
        "parseDouble",
        "(Ljava/lang/String;)D",
        &[(&s).into()],
    ) {
        Ok(value) => Ok(value.d()?),
        Err(err) => {
            if !env.exception_check()? {
                return Err(err.into());
            }
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&cause, "java/lang/NumberFormatException")? {
                env.throw(cause)?;
                return Err(err.into());
            }
            env.throw(cause)?;
            let _ = site("lambda$attributeValueToDoubleArray$3", 294).propagates(env, err);
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            // Preserve the original UTF-16, including malformed input, while
            // formatting the GATKException with the same JDK as parseDouble.
            let name = env.new_string(key)?;
            let message = crate::logging_utils::formatJava(
                env, "INFO annotation '%s' contains a non-double value '%s'", &[&name, &s],
            )?;
            Err(wrap_native_cause(
                env,
                &cause,
                &message,
                GATK_EXCEPTION,
                site("lambda$attributeValueToDoubleArray$3", 296),
            )?)
        }
    }
}

fn attributeValueToDoubleArray(
    env: &mut JNIEnv,
    value: &JObject,
    key: &str,
    missing: f64,
) -> HtsResult<Option<Vec<f64>>> {
    if value.is_null() {
        return Ok(None);
    }
    let cls = env.get_object_class(value)?;
    let mut result = Vec::new();
    if env.call_method(&cls, "isArray", "()Z", &[])?.z()? {
        let n = env
            .call_static_method(
                "java/lang/reflect/Array",
                "getLength",
                "(Ljava/lang/Object;)I",
                &[value.into()],
            )?
            .i()?;
        for i in 0..n {
            result.push(env.with_local_frame(6, |env| {
                let a = env
                    .call_static_method(
                        "java/lang/reflect/Array",
                        "get",
                        "(Ljava/lang/Object;I)Ljava/lang/Object;",
                        &[value.into(), i.into()],
                    )?
                    .l()?;
                let s = string_value(env, &a)
                    .at_pending(env, site("attributeValueToDoubleArray", 307))?;
                doubleConverter(env, key, &s, missing)
                    .at(env, site("attributeValueToDoubleArray", 307))
            })?);
        }
    } else {
        let iterable = env.find_class("java/lang/Iterable")?;
        // This direction is used by the pinned GATK release, including for a List value.
        if env
            .call_method(
                cls,
                "isAssignableFrom",
                "(Ljava/lang/Class;)Z",
                &[(&iterable).into()],
            )?
            .z()?
        {
            let it = env
                .call_method(value, "iterator", "()Ljava/util/Iterator;", &[])?
                .l()?;
            while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
                result.push(env.with_local_frame(6, |env| {
                    let next = env
                        .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    doubleConverter(env, key, &next, missing)
                        .at(env, site("attributeValueToDoubleArray", 312))
                })?);
            }
        } else {
            let s = string_value(env, value)
                .at_pending(env, site("attributeValueToDoubleArray", 314))?;
            let trimmed = env
                .call_method(s, "trim", "()Ljava/lang/String;", &[])?
                .l()?;
            let regex = env.new_string(r"\[|\]")?;
            let empty = env.new_string("")?;
            let stripped = env
                .call_method(
                    trimmed,
                    "replaceAll",
                    "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
                    &[(&regex).into(), (&empty).into()],
                )?
                .l()?;
            let comma = env.new_string(",")?;
            let fields = JObjectArray::from(
                env.call_method(
                    stripped,
                    "split",
                    "(Ljava/lang/String;)[Ljava/lang/String;",
                    &[(&comma).into()],
                )?
                .l()?,
            );
            for i in 0..env.get_array_length(&fields)? {
                result.push(env.with_local_frame(6, |env| {
                    let field = env.get_object_array_element(&fields, i)?;
                    doubleConverter(env, key, &field, missing)
                        .map_err(|failure| map_to_double_failure(env, &field, failure))
                        .at(env, site("attributeValueToDoubleArray", 316))
                })?);
            }
        }
    }
    Ok(Some(result))
}
pub(crate) fn getAttributeAsDoubleArray(
    env: &mut JNIEnv,
    genotype: &JObject,
    key: &str,
    missing: f64,
) -> HtsResult<Option<Vec<f64>>> {
    let k = env.new_string(key)?;
    let value = env
        .call_method(
            genotype,
            "getExtendedAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[(&k).into()],
        )?
        .l()?;
    attributeValueToDoubleArray(env, &value, key, missing)
        .at(env, site("getAttributeAsDoubleArray", 144))
}

/// Obtain mapToDouble/toArray frames from the active JDK on a conversion error.
fn map_to_double_failure(
    env: &mut JNIEnv,
    field: &JObject,
    error: crate::reference_types::Failure,
) -> crate::reference_types::Failure {
    let observed = (|| -> HtsResult<()> {
        let actual = env.exception_occurred()?;
        if actual.is_null() {
            return Ok(());
        }
        env.exception_clear()?;
        let strings = env.new_object_array(1, "java/lang/String", field)?;
        let stream = env
            .call_static_method(
                "java/util/Arrays",
                "stream",
                "([Ljava/lang/Object;)Ljava/util/stream/Stream;",
                &[(&strings).into()],
            )?
            .l()?;
        let arg = env.find_class("java/lang/String")?;
        let parse = crate::bucket_utils::unreflect(env, "java/lang/Double", "parseDouble", &[arg])?;
        let fun = env.find_class("java/util/function/ToDoubleFunction")?;
        let mapper = env
            .call_static_method(
                "java/lang/invoke/MethodHandleProxies",
                "asInterfaceInstance",
                "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
                &[(&fun).into(), (&parse).into()],
            )?
            .l()?;
        let doubles = env
            .call_method(
                stream,
                "mapToDouble",
                "(Ljava/util/function/ToDoubleFunction;)Ljava/util/stream/DoubleStream;",
                &[(&mapper).into()],
            )?
            .l()?;
        let collected = env.call_method(doubles, "toArray", "()[D", &[]);
        if collected.is_err() && env.exception_check()? {
            let capture = env.exception_occurred()?;
            env.exception_clear()?;
            crate::numt_diagnostics::append_stream_frames(env, &actual, &capture)?;
        }
        env.throw(actual)?;
        Ok(())
    })();
    observed.err().unwrap_or(error)
}

/// Preserve the JDK list implementations used by the original overload:
/// an input list is shared, object arrays are backed views and split strings
/// are copied into mutable ArrayLists.
pub fn attributeToList<'j>(
    env: &mut JNIEnv<'j>,
    attribute: &JObject,
) -> jni::errors::Result<JObject<'j>> {
    if attribute.is_null() {
        return env
            .call_static_method(
                "java/util/Collections",
                "emptyList",
                "()Ljava/util/List;",
                &[],
            )?
            .l();
    }
    if env.is_instance_of(attribute, "java/util/List")? {
        return env.new_local_ref(attribute);
    }
    let class = env.get_object_class(attribute)?;
    if env.call_method(&class, "isArray", "()Z", &[])?.z()? {
        let stream_sig = if env.is_instance_of(attribute, "[I")? {
            Some("([I)Ljava/util/stream/IntStream;")
        } else if env.is_instance_of(attribute, "[D")? {
            Some("([D)Ljava/util/stream/DoubleStream;")
        } else {
            None
        };
        if let Some(sig) = stream_sig {
            let stream = env
                .call_static_method("java/util/Arrays", "stream", sig, &[attribute.into()])?
                .l()?;
            let boxed = env
                .call_method(stream, "boxed", "()Ljava/util/stream/Stream;", &[])?
                .l()?;
            let collector = env
                .call_static_method(
                    "java/util/stream/Collectors",
                    "toList",
                    "()Ljava/util/stream/Collector;",
                    &[],
                )?
                .l()?;
            return env
                .call_method(
                    boxed,
                    "collect",
                    "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
                    &[(&collector).into()],
                )?
                .l();
        }
        let objects = env.find_class("[Ljava/lang/Object;")?;
        let array = env
            .call_method(
                objects,
                "cast",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[attribute.into()],
            )?
            .l()?;
        return env
            .call_static_method(
                "java/util/Arrays",
                "asList",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&array).into()],
            )?
            .l();
    }
    if env.is_instance_of(attribute, "java/lang/String")? {
        let comma = env.new_string(",")?;
        let pieces = env
            .call_method(
                attribute,
                "split",
                "(Ljava/lang/String;)[Ljava/lang/String;",
                &[(&comma).into()],
            )?
            .l()?;
        let view = crate::annotation_values::array_list(env, &JObjectArray::from(pieces))?;
        return env.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[(&view).into()],
        );
    }
    env.call_static_method(
        "java/util/Collections",
        "singletonList",
        "(Ljava/lang/Object;)Ljava/util/List;",
        &[attribute.into()],
    )?
    .l()
}

pub fn getAttributeAsLong(
    env: &mut JNIEnv,
    vc: &JObject,
    attribute: &JObject,
    defaultValue: i64,
) -> HtsResult<i64> {
    use crate::instance_method::invoke;
    crate::utils::nonNull(vc)?;
    crate::utils::nonNull(attribute)?;
    env.with_local_frame(6, |env| {
        let x = invoke!(
            env,
            vc,
            "getAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[attribute.into()]
        )?
        .l()?;
        let missing = crate::annotation_values::string_key(env, ".")?;
        if x.is_null()
            || invoke!(
                env,
                &x,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&missing).into()]
            )?
            .z()?
        {
            return Ok(defaultValue);
        }
        if env.is_instance_of(&x, "java/lang/Number")? {
            return Ok(invoke!(env, &x, "longValue", "()J", &[])?.j()?);
        }
        let string = env.find_class("java/lang/String")?;
        let x = env
            .call_method(
                &string,
                "cast",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&x).into()],
            )?
            .l()?;
        Ok(env
            .call_static_method(
                "java/lang/Long",
                "parseLong",
                "(Ljava/lang/String;)J",
                &[(&x).into()],
            )?
            .j()?)
    })
}

pub fn getVariantAttributeAsDoubleArray(
    env: &mut JNIEnv,
    vc: &JObject,
    key: &str,
) -> HtsResult<Option<Vec<f64>>> {
    env.with_local_frame(24, |env| {
        if vc.is_null() {
            const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
            return Err(crate::numt_diagnostics::native_error(
                env, "java.lang.IllegalArgumentException", "java/lang/IllegalArgumentException",
                "Null object is not allowed here.",
                &[
                    Site::new(UTILS, "nonNull", "Utils.java", 643),
                    Site::new(UTILS, "nonNull", "Utils.java", 631),
                    site("getAttributeAsDoubleArray", 115),
                ],
            )?);
        }
        let k = env.new_string(key)?;
        let value = env
            .call_method(
                vc,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&k).into()],
            )
            .at_pending(env, site("getAttributeAsDoubleArray", 116))?
            .l()?;
        attributeValueToDoubleArray(env, &value, key, -1.0)
            .at(env, site("getAttributeAsDoubleArray", 116))
    })
    .at(env, site("getAttributeAsDoubleArray", 128))
}
