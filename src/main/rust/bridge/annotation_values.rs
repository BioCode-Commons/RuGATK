//! JDK container operations shared by the HTSJDK-backed INFO annotations.
use jni::{
    errors::{Error, Result},
    objects::{JObject, JObjectArray},
    JNIEnv,
};

pub(crate) fn require_variant(env: &mut JNIEnv, variant: &JObject) -> Result<()> {
    if variant.is_null() {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "Null object is not allowed here.",
        )?;
        return Err(Error::JavaException);
    }
    Ok(())
}

pub(crate) fn empty_map<'a>(env: &mut JNIEnv<'a>) -> Result<JObject<'a>> {
    env.call_static_method(
        "java/util/Collections",
        "emptyMap",
        "()Ljava/util/Map;",
        &[],
    )?
    .l()
}

pub(crate) fn array_list<'a>(env: &mut JNIEnv<'a>, array: &JObjectArray) -> Result<JObject<'a>> {
    env.call_static_method(
        "java/util/Arrays",
        "asList",
        "([Ljava/lang/Object;)Ljava/util/List;",
        &[array.into()],
    )?
    .l()
}

pub(crate) fn string_key<'a>(env: &mut JNIEnv<'a>, value: &str) -> Result<JObject<'a>> {
    let value = env.new_string(value)?;
    env.call_method(value, "intern", "()Ljava/lang/String;", &[])?
        .l()
}

/// The release shades its Guava classes. Use the same immutable map and boxed count.
#[allow(non_snake_case)]
pub(crate) fn immutableLongMap<'j>(
    env: &mut JNIEnv<'j>,
    key: &str,
    count: i64,
) -> Result<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        let key = string_key(env, key)?;
        let value = env
            .call_static_method("java/lang/Long", "valueOf", "(J)Ljava/lang/Long;", &[count.into()])?
            .l()?;
        env.call_static_method(
            "org/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableMap",
            "of",
            concat!(
                "(Ljava/lang/Object;Ljava/lang/Object;)",
                "Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableMap;"
            ),
            &[(&key).into(), (&value).into()],
        )?.l()
    })
}

pub(crate) fn put(env: &mut JNIEnv, map: &JObject, name: &str, value: &JObject) -> Result<()> {
    let key = string_key(env, name)?;
    env.call_method(
        map,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&key).into(), value.into()],
    )?;
    Ok(())
}

/// Visit the original HTSJDK iterator in order. Method IDs are scoped to one
/// invocation, so a different JVM or class loader can supply a new iterator.
pub(crate) fn for_each_genotype<'a>(
    env: &mut JNIEnv<'a>,
    genotypes: &JObject,
    genotype_class: &jni::objects::JClass,
    mut visit: impl FnMut(&mut JNIEnv<'a>, &JObject<'a>) -> Result<()>,
) -> Result<()> {
    let iter = env
        .call_method(genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    for_each_genotype_iterator(env, &iter, |env, genotype| {
        if genotype.is_null() || !env.is_instance_of(genotype, genotype_class)? {
            if genotype.is_null() {
                env.throw_new("java/lang/NullPointerException", "genotype is null")?;
            } else {
                env.call_method(
                    genotype_class,
                    "cast",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[genotype.into()],
                )?;
            }
            return Err(Error::JavaException);
        }
        visit(env, genotype)?;
        Ok(true)
    })
    .map(|_| ())
}

pub(crate) fn for_each_genotype_iterator<'a>(
    env: &mut JNIEnv<'a>,
    iter: &JObject,
    mut visit: impl FnMut(&mut JNIEnv<'a>, &JObject<'a>) -> Result<bool>,
) -> Result<bool> {
    for_each_local_genotype(env, iter, |env, genotype| visit(env, &genotype))
}

/// A caller can keep the original local reference for another operation
/// in the same frame, without duplicating or globalizing the reference.
pub(crate) fn for_each_local_genotype<'a>(
    env: &mut JNIEnv<'a>,
    iter: &JObject,
    mut visit: impl FnMut(&mut JNIEnv<'a>, jni::objects::AutoLocal<'a, JObject<'a>>) -> Result<bool>,
) -> Result<bool> {
    use jni::signature::{Primitive, ReturnType};
    let class = env.get_object_class(iter)?;
    let has_next = env.get_method_id(&class, "hasNext", "()Z")?;
    let next = env.get_method_id(&class, "next", "()Ljava/lang/Object;")?;
    loop {
        // Both methods were looked up on this iterator's live class and take no arguments.
        let has_more = unsafe {
            env.call_method_unchecked(
                iter,
                has_next,
                ReturnType::Primitive(Primitive::Boolean),
                &[],
            )?
            .z()?
        };
        if !has_more {
            return Ok(true);
        }
        let value = unsafe {
            env.call_method_unchecked(iter, next, ReturnType::Object, &[])?
                .l()?
        };
        let genotype = env.auto_local(value);
        if !visit(env, genotype)? {
            return Ok(false);
        }
    }
}
