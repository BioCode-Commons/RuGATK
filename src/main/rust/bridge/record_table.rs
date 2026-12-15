//! File conversion and try-with-resources boundaries used by the contamination tables.
use crate::java_stack_trace::Site;
use crate::reference_types::{exception_if, nio, text, Failure, HtsResult};
use jni::{
    objects::{JObject, JThrowable},
    JNIEnv,
};

pub(crate) fn file_to_path<'j>(env: &mut JNIEnv<'j>, file: &JObject) -> HtsResult<JObject<'j>> {
    if file.is_null() {
        Ok(JObject::null())
    } else {
        nio(env, file)
    }
}

pub(crate) fn non_null(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub(crate) fn translate_io<T>(
    env: &mut JNIEnv,
    result: HtsResult<T>,
    file: &JObject,
    operation: &str,
    catch_site: crate::java_stack_trace::Site,
) -> HtsResult<T> {
    if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
        let name = text(env, file, "toString")?;
        Err(Failure(
            2,
            format!("Encountered an IO exception while {operation} {name}."),
        ).with_java_trace("org.broadinstitute.hellbender.exceptions.UserException", &[catch_site]))
    } else {
        result
    }
}

pub(crate) fn finish<T>(
    env: &mut JNIEnv,
    body: HtsResult<T>,
    close: impl FnOnce(&mut JNIEnv) -> HtsResult<()>,
) -> HtsResult<T> {
    let primary = if body.is_err() && env.exception_check()? {
        let thrown = env.exception_occurred()?;
        env.exception_clear()?;
        Some(thrown)
    } else {
        None
    };
    let closed = close(env);
    if let Some(primary) = primary {
        if env.exception_check()? {
            let suppressed = env.exception_occurred()?;
            env.exception_clear()?;
            env.call_method(
                &primary,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&suppressed).into()],
            )?;
        }
        env.throw(primary)?;
    } else if body.is_err() && env.exception_check()? {
        env.exception_clear()?;
    }
    let value = body?;
    closed?;
    Ok(value)
}

/// TableReader.iterator().hasNext() translates an IOException raised during iteration.
pub(crate) fn iterator_result<T>(env: &mut JNIEnv, result: HtsResult<T>) -> HtsResult<T> {
    if result.is_err() {
        if let Some(cause) = exception_if(env, "java/io/IOException")? {
            let unchecked = env.new_object(
                "java/io/UncheckedIOException",
                "(Ljava/io/IOException;)V",
                &[(&cause).into()],
            )?;
            env.throw(JThrowable::from(unchecked))?;
        }
    }
    result
}

pub(crate) fn at(mut error: Failure, sites: &[Site]) -> Failure {
    if let Some(trace) = error.2.as_mut() {
        *trace = sites
            .iter()
            .fold(Failure(3, std::mem::take(trace)), |e, s| s.native(e))
            .1;
    }
    error.at_runtime(sites)
}
