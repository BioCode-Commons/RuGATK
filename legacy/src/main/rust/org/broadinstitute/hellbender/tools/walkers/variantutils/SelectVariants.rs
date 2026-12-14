//! INFO attribute reordering after sample subsetting in SelectVariants.
#![allow(non_snake_case)]
use jni::{
    errors::Result,
    objects::{GlobalRef, JClass, JIntArray, JMethodID, JObject, JObjectArray, JValue},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::sync::OnceLock;

struct ArrayListMethods {
    class: GlobalRef,
    constructor: JMethodID,
    add: JMethodID,
}

fn arrayListMethods(env: &mut JNIEnv) -> Result<&'static ArrayListMethods> {
    static METHODS: OnceLock<ArrayListMethods> = OnceLock::new();
    if let Some(methods) = METHODS.get() {
        return Ok(methods);
    }
    let class = env.find_class("java/util/ArrayList")?;
    let methods = ArrayListMethods {
        constructor: env.get_method_id(&class, "<init>", "()V")?,
        add: env.get_method_id(&class, "add", "(Ljava/lang/Object;)Z")?,
        class: env.new_global_ref(class)?,
    };
    Ok(METHODS.get_or_init(|| methods))
}

/// The release's checked exceptional path stays in the original Java frame.
/// Read indices in bounded pieces; a large caller-supplied mapping must not
/// require an additional native allocation proportional to its length.
pub fn getReorderedAttributes<'j>(
    env: &mut JNIEnv<'j>,
    tokens: &JObjectArray<'j>,
    old_to_new_index_ordering: &JIntArray<'j>,
) -> Result<JObject<'j>> {
    if tokens.is_null() {
        return Ok(JObject::null());
    }
    let size = env.get_array_length(old_to_new_index_ordering)?;
    const CHUNK: usize = 32;
    let mut buffer = [0; CHUNK];
    let mut start = 0;
    if size > 0 {
        let token_count = env.get_array_length(tokens)?;
        while start < size {
            let count = (size - start).min(buffer.len() as i32);
            let chunk = &mut buffer[..count as usize];
            env.get_int_array_region(old_to_new_index_ordering, start, chunk)?;
            if chunk.iter().any(|&index| index < 0 || index >= token_count) {
                return Ok(JObject::null());
            }
            start += count;
        }
    }
    // The original collector creates an ordinary ArrayList with its no-arg
    // constructor and performs add() in order. Preserve that capacity behavior.
    let methods = arrayListMethods(env)?;
    let class: &JClass = methods.class.as_obj().into();
    // The constructor and add IDs were resolved on this exact bootstrap class.
    let result = unsafe { env.new_object_unchecked(class, methods.constructor, &[])? };
    start = 0;
    while start < size {
        let count = (size - start).min(buffer.len() as i32);
        let chunk = &mut buffer[..count as usize];
        if size > CHUNK as i32 {
            env.get_int_array_region(old_to_new_index_ordering, start, chunk)?;
        }
        for &index in chunk.iter() {
            let element = env.get_object_array_element(tokens, index)?;
            let element = env.auto_local(element);
            unsafe {
                env.call_method_unchecked(
                    &result, methods.add, ReturnType::Primitive(Primitive::Boolean),
                    &[JValue::Object(&element).as_jni()],
                )?;
            }
        }
        start += count;
    }
    Ok(result)
}
