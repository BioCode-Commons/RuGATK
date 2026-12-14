//! JNI values used for reference interval and output operations.
use jni::{
    errors::Error as JniError,
    objects::{JObject, JString},
    JNIEnv,
};
#[derive(Debug)]
pub struct DetailedFailure(pub u8, pub String, pub Option<String>);
pub type Failure = DetailedFailure;
#[allow(non_snake_case)]
pub fn Failure(code: u8, message: String) -> Failure {
    DetailedFailure(code, message, None)
}
impl DetailedFailure {
    pub(crate) fn with_java_trace(
        mut self,
        class: &str,
        sites: &[crate::java_stack_trace::Site],
    ) -> Self {
        let mut trace = Failure(self.0, format!("{class}: {}", self.1));
        for site in sites {
            trace = site.native(trace);
        }
        self.2 = Some(trace.1);
        self
    }
}

pub(crate) type HtsResult<T> = std::result::Result<T, Failure>;

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(&self.1)
    }
}
impl std::error::Error for Failure {}

impl From<String> for Failure {
    fn from(message: String) -> Self {
        Failure(1, message)
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        Failure(1, message.to_owned())
    }
}
impl From<JniError> for Failure {
    fn from(e: JniError) -> Self {
        Failure(3, e.to_string())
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

fn method_type<'j>(
    env: &mut JNIEnv<'j>,
    loader: &JObject,
    descriptor: &str,
) -> HtsResult<JObject<'j>> {
    let descriptor = env.new_string(descriptor)?;
    Ok(env
        .call_static_method(
            "java/lang/invoke/MethodType",
            "fromMethodDescriptorString",
            "(Ljava/lang/String;Ljava/lang/ClassLoader;)Ljava/lang/invoke/MethodType;",
            &[(&descriptor).into(), loader.into()],
        )?
        .l()?)
}

/// Links a Java method reference with the same erased and instantiated types as javac.
pub(crate) struct MethodReference<'a> {
    pub(crate) owner: &'a str,
    pub(crate) name: &'a str,
    pub(crate) method: &'a str,
    pub(crate) sam: &'a str,
    pub(crate) factory: &'a str,
    pub(crate) erased: &'a str,
    pub(crate) typed: &'a str,
}
impl MethodReference<'_> {
    pub(crate) fn link<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        caller_class: &str,
        receiver: Option<&JObject>,
    ) -> HtsResult<JObject<'j>> {
        let caller = env.find_class(caller_class)?;
        let loader = env
            .call_method(&caller, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?
            .l()?;
        let trusted = env
            .get_static_field(
                "java/lang/invoke/MethodHandles$Lookup",
                "IMPL_LOOKUP",
                "Ljava/lang/invoke/MethodHandles$Lookup;",
            )?
            .l()?;
        let lookup = env
            .call_method(
                trusted,
                "in",
                "(Ljava/lang/Class;)Ljava/lang/invoke/MethodHandles$Lookup;",
                &[(&caller).into()],
            )?
            .l()?;
        let owner = env.find_class(self.owner)?;
        let name = env.new_string(self.name)?;
        let method = method_type(env, &loader, self.method)?;
        let target = env.call_method(
            &lookup,
            "findVirtual",
            "(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
            &[(&owner).into(), (&name).into(), (&method).into()],
        )?.l()?;
        let sam = env.new_string(self.sam)?;
        let factory = method_type(env, &loader, self.factory)?;
        let erased = method_type(env, &loader, self.erased)?;
        let typed = method_type(env, &loader, self.typed)?;
        let site = env.call_static_method(
            "java/lang/invoke/LambdaMetafactory",
            "metafactory",
            "(Ljava/lang/invoke/MethodHandles$Lookup;Ljava/lang/String;Ljava/lang/invoke/MethodType;Ljava/lang/invoke/MethodType;Ljava/lang/invoke/MethodHandle;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/CallSite;",
            &[
                (&lookup).into(), (&sam).into(), (&factory).into(),
                (&erased).into(), (&target).into(), (&typed).into(),
            ],
        )?.l()?;
        let handle = env
            .call_method(site, "getTarget", "()Ljava/lang/invoke/MethodHandle;", &[])?
            .l()?;
        let arguments = env.new_object_array(
            i32::from(receiver.is_some()),
            "java/lang/Object",
            JObject::null(),
        )?;
        if let Some(receiver) = receiver {
            env.set_object_array_element(&arguments, 0, receiver)?;
        }
        Ok(env
            .call_method(
                handle,
                "invokeWithArguments",
                "([Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&arguments).into()],
            )?
            .l()?)
    }
}
