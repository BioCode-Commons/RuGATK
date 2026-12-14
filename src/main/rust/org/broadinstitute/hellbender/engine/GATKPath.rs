//! Provider-aware conversion implemented by GATKPath.toPath in the pinned release.
#![allow(non_snake_case)]
use crate::java_stack_trace::{AtJavaSite, Site};
use crate::reference_types::{exception_if, text, HtsResult};
use jni::{
    objects::{JClass, JObject, JThrowable, JValue, JValueOwned},
    sys::{jboolean, jint, jobject},
    JNIEnv, NativeMethod,
};

pub(crate) fn toPath<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    let site = |line| {
        Site::new(
            "org.broadinstitute.hellbender.engine.GATKPath",
            "toPath",
            "GATKPath.java",
            line,
        )
    };
    if text(env, path, "getScheme")? == "gs" {
        let raw = text(env, path, "getURIString")?;
        let nio = crate::bucket_utils::getPathOnGcs(env, &raw).at(env, site(65))?;
        env.call_method(
            path,
            "setCachedPath",
            "(Ljava/nio/file/Path;)V",
            &[(&nio).into()],
        )?;
        return Ok(nio);
    }
    match hts_super(env, path, "toPath", "()Ljava/nio/file/Path;", &[]).and_then(|v| v.l()) {
        Ok(value) => Ok(value),
        Err(err) => {
            let Some(original) = exception_if(env, "java/nio/file/FileSystemNotFoundException")?
            else {
                return Err(site(70).callback_error(env, err));
            };
            let thread = env
                .call_static_method(
                    "java/lang/Thread",
                    "currentThread",
                    "()Ljava/lang/Thread;",
                    &[],
                )?
                .l()?;
            let loader = env
                .call_method(
                    thread,
                    "getContextClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            if loader.is_null() {
                env.throw(jni::objects::JThrowable::from(original))?;
                return Err(site(70).callback_error(env, err));
            }
            let uri = env
                .call_method(path, "getURI", "()Ljava/net/URI;", &[])?
                .l()?;
            match crate::io_utils::new_file_system_path(env, &uri, &loader) {
                Ok(path) => Ok(path),
                Err(e) => {
                    if let Some(underlying) = exception_if(env, "java/io/IOException")? {
                        env.throw(jni::objects::JThrowable::from(underlying))?;
                        let failure = site(77).callback_error(env, e);
                        let cause = env.exception_occurred()?;
                        env.exception_clear()?;
                        let message = env.new_string("IOException loading new file system")?;
                        let wrapper = env.new_object(
                            "org/broadinstitute/hellbender/exceptions/GATKException",
                            "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                            &[(&message).into(), (&cause).into()],
                        )?;
                        site(79).callback_frame(env, &wrapper)?;
                        env.throw(jni::objects::JThrowable::from(wrapper))?;
                        return Err(failure);
                    }
                    Err(site(77).callback_error(env, e))
                }
            }
        }
    }
}

pub(crate) const CLASS: &str = "org/broadinstitute/hellbender/engine/GATKPath";
const TAG: &str = "Lorg/broadinstitute/barclay/argparser/TaggedArgument;";
const STR: &str = "Ljava/lang/String;";
const MAP: &str = "Ljava/util/Map;";

/// JNI equivalent of Java's invokespecial. The superclass and exact JVM signature
/// are resolved before invoking the receiver, so the Rust callback cannot dispatch to itself.
fn hts_super<'j>(
    env: &mut JNIEnv<'j>,
    object: &JObject,
    name: &str,
    sig: &str,
    args: &[JValue],
) -> jni::errors::Result<JValueOwned<'j>> {
    let class = env.find_class("htsjdk/io/HtsPath")?;
    let method = env.get_method_id(&class, name, sig)?;
    let args: Vec<_> = args.iter().map(JValue::as_jni).collect();
    let raw = env.get_raw();
    let recv = object.as_raw();
    let class = class.as_raw();
    let id = method.into_raw();
    let args = args.as_ptr();
    let result = unsafe {
        match sig.as_bytes().last() {
            Some(b'Z') => {
                JValueOwned::Bool(((**raw).CallNonvirtualBooleanMethodA.expect("JNI 1.8"))(
                    raw, recv, class, id, args,
                ))
            }
            Some(b'I') => JValueOwned::Int(((**raw).CallNonvirtualIntMethodA.expect("JNI 1.8"))(
                raw, recv, class, id, args,
            )),
            _ => JValueOwned::Object(JObject::from_raw(((**raw)
                .CallNonvirtualObjectMethodA
                .expect("JNI 1.8"))(
                raw, recv, class, id, args
            ))),
        }
    };
    if env.exception_check()? {
        Err(jni::errors::Error::JavaException)
    } else {
        Ok(result)
    }
}

fn finish<T: Default>(env: &mut JNIEnv, value: HtsResult<T>) -> T {
    match value {
        Ok(v) => v,
        Err(e) => {
            if !env.exception_check().unwrap_or(true) {
                let _ = env.throw_new("java/lang/IllegalStateException", e.to_string());
            }
            T::default()
        }
    }
}
extern "system" fn get_tag(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let v = (|| Ok(e.get_field(o, "tagName", STR)?.l()?.into_raw()))();
    finish(&mut e, v)
}
extern "system" fn set_tag(mut e: JNIEnv, _adapter: JClass, o: JObject, v: JObject) {
    let r = e
        .set_field(o, "tagName", STR, (&v).into())
        .map_err(Into::into);
    finish(&mut e, r)
}
extern "system" fn get_attributes(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let v = (|| Ok(e.get_field(o, "tagAttributes", MAP)?.l()?.into_raw()))();
    finish(&mut e, v)
}
extern "system" fn set_attributes(mut e: JNIEnv, _adapter: JClass, o: JObject, v: JObject) {
    let r = e
        .set_field(o, "tagAttributes", MAP, (&v).into())
        .map_err(Into::into);
    finish(&mut e, r)
}
extern "system" fn copy_tags(mut e: JNIEnv, _adapter: JClass, o: JObject, source: JObject) {
    let r = (|| {
        let n = e
            .call_method(&source, "getTag", "()Ljava/lang/String;", &[])?
            .l()?;
        if !n.is_null() {
            e.call_method(&o, "setTag", "(Ljava/lang/String;)V", &[(&n).into()])?;
        }
        let map = e
            .call_method(source, "getTagAttributes", "()Ljava/util/Map;", &[])?
            .l()?;
        if !map.is_null() {
            let copy = e.new_object("java/util/HashMap", "(Ljava/util/Map;)V", &[(&map).into()])?;
            e.call_method(
                o,
                "setTagAttributes",
                "(Ljava/util/Map;)V",
                &[(&copy).into()],
            )?;
        }
        Ok(())
    })();
    finish(&mut e, r)
}
fn tags_equal(e: &mut JNIEnv, first: &JObject, second: &JObject) -> HtsResult<bool> {
    for (name, sig) in [
        ("getTag", "()Ljava/lang/String;"),
        ("getTagAttributes", "()Ljava/util/Map;"),
    ] {
        let a = e.call_method(first, name, sig, &[])?.l()?;
        let b = e.call_method(second, name, sig, &[])?.l()?;
        if !e
            .call_static_method(
                "java/util/Objects",
                "equals",
                "(Ljava/lang/Object;Ljava/lang/Object;)Z",
                &[(&a).into(), (&b).into()],
            )?
            .z()?
        {
            return Ok(false);
        }
    }
    Ok(true)
}
extern "system" fn tags_equal_callback(
    mut e: JNIEnv,
    _c: JClass,
    a: JObject,
    b: JObject,
) -> jboolean {
    let r = tags_equal(&mut e, &a, &b).map(u8::from);
    finish(&mut e, r)
}
extern "system" fn equals(mut e: JNIEnv, _adapter: JClass, o: JObject, other: JObject) -> jboolean {
    let r = (|| {
        if e.is_same_object(&o, &other)? {
            return Ok(1);
        }
        if other.is_null()
            || !e.is_instance_of(&other, CLASS)?
            || !hts_super(
                &mut e,
                &o,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&other).into()],
            )?
            .z()?
        {
            return Ok(0);
        }
        tags_equal(&mut e, &o, &other).map(u8::from)
    })();
    finish(&mut e, r)
}
extern "system" fn hash_code(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jint {
    let r = (|| {
        let mut h = hts_super(&mut e, &o, "hashCode", "()I", &[])?.i()?;
        let name = e.get_field(&o, "tagName", STR)?.l()?;
        if !name.is_null() {
            h = h
                .wrapping_mul(31)
                .wrapping_add(e.call_method(name, "hashCode", "()I", &[])?.i()?);
        }
        let attrs = e
            .call_method(o, "getTagAttributes", "()Ljava/util/Map;", &[])?
            .l()?;
        if !attrs.is_null() {
            h = h
                .wrapping_mul(31)
                .wrapping_add(e.call_method(attrs, "hashCode", "()I", &[])?.i()?);
        }
        Ok(h)
    })();
    finish(&mut e, r)
}
extern "system" fn display(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let r = (|| {
        let base = hts_super(&mut e, &o, "toString", "()Ljava/lang/String;", &[])?.l()?;
        let attrs = e
            .call_method(&o, "getTagAttributes", "()Ljava/util/Map;", &[])?
            .l()?;
        if attrs.is_null() {
            return Ok(base.into_raw());
        }
        let empty = e.new_string("")?;
        let tag=e.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser","getDisplayString","(Ljava/lang/String;Lorg/broadinstitute/barclay/argparser/TaggedArgument;)Ljava/lang/String;",&[(&empty).into(),(&o).into()])?.l()?;
        Ok(e.call_method(
            base,
            "concat",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&tag).into()],
        )?
        .l()?
        .into_raw())
    })();
    finish(&mut e, r)
}
extern "system" fn is_hadoop(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jboolean {
    let r = text(&mut e, &o, "getScheme").map(|s| u8::from(s == "hdfs"));
    finish(&mut e, r)
}
extern "system" fn path(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let r = toPath(&mut e, &o).map(JObject::into_raw);
    finish(&mut e, r)
}
fn stream<'j>(e: &mut JNIEnv<'j>, o: &JObject, input: bool) -> HtsResult<JObject<'j>> {
    if !e.call_method(o, "isPath", "()Z", &[])?.z()? {
        let reason = e
            .call_method(o, "getToPathFailureReason", "()Ljava/lang/String;", &[])?
            .l()?;
        let ex = e.new_object(
            "org/broadinstitute/hellbender/exceptions/UserException",
            "(Ljava/lang/String;)V",
            &[(&reason).into()],
        )?;
        e.throw(JThrowable::from(ex))?;
        return Err(jni::errors::Error::JavaException.into());
    }
    let uri = e.call_method(o, "getURI", "()Ljava/net/URI;", &[])?.l()?;
    let call = (|| {
        if text(e, &uri, "getScheme")? == "hdfs" {
            let raw = e
                .call_method(o, "getURIString", "()Ljava/lang/String;", &[])?
                .l()?;
            let p = e.new_object(
                "org/apache/hadoop/fs/Path",
                "(Ljava/lang/String;)V",
                &[(&raw).into()],
            )?;
            let config = e.new_object("org/apache/hadoop/conf/Configuration", "()V", &[])?;
            let fs = e
                .call_method(
                    &p,
                    "getFileSystem",
                    "(Lorg/apache/hadoop/conf/Configuration;)Lorg/apache/hadoop/fs/FileSystem;",
                    &[(&config).into()],
                )?
                .l()?;
            let (method, sig) = if input {
                (
                    "open",
                    "(Lorg/apache/hadoop/fs/Path;)Lorg/apache/hadoop/fs/FSDataInputStream;",
                )
            } else {
                (
                    "create",
                    "(Lorg/apache/hadoop/fs/Path;)Lorg/apache/hadoop/fs/FSDataOutputStream;",
                )
            };
            Ok(e.call_method(fs, method, sig, &[(&p).into()])?.l()?)
        } else {
            let (method, sig) = if input {
                ("getInputStream", "()Ljava/io/InputStream;")
            } else {
                ("getOutputStream", "()Ljava/io/OutputStream;")
            };
            Ok(hts_super(e, o, method, sig, &[])?.l()?)
        }
    })();
    if call.is_err() {
        if let Some(cause) = exception_if(e, "java/io/IOException")? {
            let raw = text(e, o, "getRawInputString")?;
            let (class, msg) = if input {
                (
                    "org/broadinstitute/hellbender/exceptions/UserException$CouldNotReadInputFile",
                    format!("Couldn't read file {raw}. Error was: Can't create input stream"),
                )
            } else {
                let m = e
                    .call_method(&cause, "getMessage", "()Ljava/lang/String;", &[])?
                    .l()?;
                let msg = if m.is_null() {
                    let c = e.get_object_class(&cause)?;
                    text(e, &c, "getName")?
                } else {
                    text(e, &m, "toString")?
                };
                ("org/broadinstitute/hellbender/exceptions/UserException$CouldNotCreateOutputFile",format!("Couldn't write file {raw} because Can't create output stream with exception {msg}"))
            };
            let message = e.new_string(msg)?;
            let ex = e.new_object(
                class,
                "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                &[(&message).into(), (&cause).into()],
            )?;
            e.throw(JThrowable::from(ex))?;
        }
    }
    call
}
extern "system" fn input_stream(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let r = stream(&mut e, &o, true).map(JObject::into_raw);
    finish(&mut e, r)
}
extern "system" fn output_stream(mut e: JNIEnv, _adapter: JClass, o: JObject) -> jobject {
    let r = stream(&mut e, &o, false).map(JObject::into_raw);
    finish(&mut e, r)
}
macro_rules! bytes {
    ($name:literal) => {
        include_bytes!(concat!(env!("OUT_DIR"), "/", $name, ".class")).as_slice()
    };
}
pub(crate) fn install(env: &mut JNIEnv) -> HtsResult<()> {
    // Class definitions are scoped to a VM's application loader. Repeated or concurrent arg parsing shares these definitions.
    static GUARD: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _lock = GUARD
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if env.find_class(CLASS).is_ok() {
        return Ok(());
    }
    if exception_if(env, "java/lang/NoClassDefFoundError")?.is_none() {
        return Err(jni::errors::Error::JavaException.into());
    }
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    for (name, data) in [
        (
            "org/broadinstitute/hellbender/exceptions/GATKException",
            bytes!("GATKException"),
        ),
        (
            "org/broadinstitute/hellbender/exceptions/UserException",
            bytes!("UserException"),
        ),
        (
            "org/broadinstitute/hellbender/exceptions/UserException$CouldNotReadInputFile",
            bytes!("UserException$CouldNotReadInputFile"),
        ),
        (
            "org/broadinstitute/hellbender/exceptions/UserException$CouldNotCreateOutputFile",
            bytes!("UserException$CouldNotCreateOutputFile"),
        ),
    ] {
        env.define_class(name, &loader, data)?;
    }
    let c = env.define_class(
        "org/biocodecommons/rugatk/bridge/GATKPathMethods",
        &loader,
        bytes!("GATKPathMethods"),
    )?;
    env.define_class(CLASS, &loader, bytes!("GATKPath"))?;
    macro_rules! native {
        ($n:literal,$s:expr,$f:ident) => {
            NativeMethod {
                name: $n.into(),
                sig: if $n == "tagNameAndAttributesAreEqual" {
                    String::from($s)
                } else {
                    format!(
                        "(L{CLASS};{}",
                        String::from($s)
                            .strip_prefix('(')
                            .expect("method descriptor")
                    )
                }
                .into(),
                fn_ptr: $f as *mut std::ffi::c_void,
            }
        };
    }
    env.register_native_methods(
        c,
        &[
            native!("getTag", "()Ljava/lang/String;", get_tag),
            native!("setTag", "(Ljava/lang/String;)V", set_tag),
            native!("getTagAttributes", "()Ljava/util/Map;", get_attributes),
            native!("setTagAttributes", "(Ljava/util/Map;)V", set_attributes),
            native!(
                "copyTags",
                "(Lorg/broadinstitute/hellbender/engine/GATKPath;)V",
                copy_tags
            ),
            native!("equals", "(Ljava/lang/Object;)Z", equals),
            native!("hashCode", "()I", hash_code),
            native!("toString", "()Ljava/lang/String;", display),
            native!(
                "tagNameAndAttributesAreEqual",
                format!("({TAG}{TAG})Z"),
                tags_equal_callback
            ),
            native!("toPath", "()Ljava/nio/file/Path;", path),
            native!("isHadoopURL", "()Z", is_hadoop),
            native!("getInputStream", "()Ljava/io/InputStream;", input_stream),
            native!("getOutputStream", "()Ljava/io/OutputStream;", output_stream),
        ],
    )?;
    Ok(())
}

pub(crate) fn parse<'j>(
    env: &mut JNIEnv<'j>,
    field: &str,
    raw: &str,
    tag: Option<&str>,
) -> HtsResult<JObject<'j>> {
    install(env)?;
    let value = env.new_string(raw)?;
    let path=env.new_object(CLASS,"(Ljava/lang/String;)V",&[(&value).into()]).map_err(|e|{
        if env.exception_check().unwrap_or(false){let _=env.exception_clear();crate::reference_types::Failure(1,format!("Argument {field} has a bad value: {raw}. Failure constructing 'GATKPath' from the string '{raw}'."))}else{e.into()}
    })?;
    let field = env.new_string(field)?;
    let tag = tag
        .map(|s| env.new_string(s))
        .transpose()?
        .map(JObject::from)
        .unwrap_or_default();
    env.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser","populateArgumentTags","(Lorg/broadinstitute/barclay/argparser/TaggedArgument;Ljava/lang/String;Ljava/lang/String;)V",&[(&path).into(),(&field).into(),(&tag).into()])?;
    Ok(path)
}

pub(crate) fn getInputStream<'j>(env:&mut JNIEnv<'j>, raw:&str) -> HtsResult<JObject<'j>> {
    let path = parse(env,"input",raw,None)?;
    Ok(env.call_method(path,"getInputStream","()Ljava/io/InputStream;",&[])?.l()?)
}
pub(crate) fn getOutputStream<'j>(env:&mut JNIEnv<'j>, raw:&str) -> HtsResult<JObject<'j>> {
    let path = parse(env,"output",raw,None)?;
    Ok(env.call_method(path,"getOutputStream","()Ljava/io/OutputStream;",&[])?.l()?)
}
