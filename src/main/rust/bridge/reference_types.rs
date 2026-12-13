//! JNI values used for reference interval and output operations.
use jni::{
    errors::Error as JniError,
    objects::{JObject, JString},
    JNIEnv,
};
#[derive(Debug)]
pub struct Failure(pub u8, pub String);
pub(crate) type HtsResult<T> = std::result::Result<T, Failure>;

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(&self.1)
    }
}
impl std::error::Error for Failure {}

impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self(1, message)
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        Self(1, message.to_owned())
    }
}
impl From<JniError> for Failure {
    fn from(e: JniError) -> Self {
        Self(3, e.to_string())
    }
}
pub(crate) fn pending(env: &mut JNIEnv, failure: Failure) -> Failure {
    if !env.exception_check().unwrap_or(false) {
        return failure;
    }
    let Ok(e) = env.exception_occurred() else {
        return failure;
    };
    if env.exception_clear().is_err() {
        return failure;
    }
    let Ok(message) = text(env, &e, "toString") else {
        return failure;
    };
    Failure(failure.0, format!("{}: {message}", failure.1))
}
pub(crate) fn text(env: &mut JNIEnv, obj: &JObject, method: &str) -> HtsResult<String> {
    let s = JString::from(
        env.call_method(obj, method, "()Ljava/lang/String;", &[])?
            .l()?,
    );
    let value: String = env.get_string(&s)?.into();
    Ok(value)
}

pub(crate) fn hts_path<'j>(env: &mut JNIEnv<'j>, value: &str) -> HtsResult<JObject<'j>> {
    let s = env.new_string(value)?;
    let p = env.new_object("htsjdk/io/HtsPath", "(Ljava/lang/String;)V", &[(&s).into()])?;
    if text(env, &p, "getScheme")? != "file" {
        return Err(Failure(
            1,
            format!("Only local file paths are supported for reference traversal: {value}"),
        ));
    }
    Ok(p)
}
pub(crate) fn nio<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_method(path, "toPath", "()Ljava/nio/file/Path;", &[])?
        .l()?)
}
pub(crate) fn exists(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    let options = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    Ok(env
        .call_static_method(
            "java/nio/file/Files",
            "exists",
            "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
            &[path.into(), (&options).into()],
        )?
        .z()?)
}

pub(crate) fn dictionary<'j>(env: &mut JNIEnv<'j>, source: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_method(
            source,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?)
}

pub(crate) fn get_sequences(env: &mut JNIEnv, dict: &JObject) -> HtsResult<Vec<(String, i32)>> {
    let n = env.call_method(dict, "size", "()I", &[])?.i()?;
    let mut records = Vec::with_capacity(n as usize);
    for i in 0..n {
        records.push(env.with_local_frame(8, |env| -> HtsResult<_> {
            let s = env
                .call_method(
                    dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[i.into()],
                )?
                .l()?;
            Ok((
                text(env, &s, "getSequenceName")?,
                env.call_method(&s, "getSequenceLength", "()I", &[])?.i()?,
            ))
        })?);
    }
    Ok(records)
}

// Return an exception of the requested type, keeping other exceptions pending for the caller.
pub(crate) fn exception_if<'j>(env: &mut JNIEnv<'j>, kind: &str) -> HtsResult<Option<JObject<'j>>> {
    if !env.exception_check()? {
        return Ok(None);
    }
    let exc = env.exception_occurred()?;
    env.exception_clear()?;
    if env.is_instance_of(&exc, kind)? {
        Ok(Some(exc.into()))
    } else {
        env.throw(exc)?;
        Ok(None)
    }
}
