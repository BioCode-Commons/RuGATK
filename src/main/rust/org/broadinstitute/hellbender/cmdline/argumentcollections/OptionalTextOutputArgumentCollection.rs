//! OptionalTextOutputArgumentCollection.print(Object) overwrites the supplied output.
use crate::java_stack_trace::{CallerScope, Site};
use crate::reference_types::{hts_path, nio, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn print(env: &mut JNIEnv, raw: Option<&str>, value: &str) -> HtsResult<()> {
    print_with_caller(env, raw, value, None)
}

pub(crate) fn print_on_traversal_success(
    env: &mut JNIEnv,
    raw: Option<&str>,
    value: &str,
    caller: Site,
) -> HtsResult<()> {
    print_with_caller(env, raw, value, Some(caller))
}

fn print_with_caller(
    env: &mut JNIEnv,
    raw: Option<&str>,
    value: &str,
    caller: Option<Site>,
) -> HtsResult<()> {
    let Some(raw) = raw else { return Ok(()) };
    let hts = hts_path(env, raw)?;
    let path = nio(env, &hts)?;
    let string = env.new_string(value)?;
    let bytes = env.call_method(&string, "getBytes", "()[B", &[])?.l()?;
    let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    match env.call_static_method(
        "java/nio/file/Files",
        "write",
        "(Ljava/nio/file/Path;[B[Ljava/nio/file/OpenOption;)Ljava/nio/file/Path;",
        &[(&path).into(), (&bytes).into(), (&options).into()],
    ) {
        Ok(_) => Ok(()),
        Err(jni::errors::Error::JavaException) => {
            let err = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&err, "java/io/IOException")? {
                let message = text(env, &hts, "toString")?;
                if let Some(site) = caller {
                    return Err(output_failure(env, &err, message, site)?);
                }
                return Err(Failure(2, message));
            }
            Err(Failure(3, text(env, &err, "toString")?))
        }
        Err(error) => Err(error.into()),
    }
}

/// Retain the original Files.write exception, including its JVM-specific
/// provider frames, when the user requests a full diagnostic.
fn output_failure(
    env: &mut JNIEnv,
    cause: &JObject,
    message: String,
    caller: Site,
) -> HtsResult<Failure> {
    let print = |line| Site::new(
        "org.broadinstitute.hellbender.cmdline.argumentcollections.OptionalTextOutputArgumentCollection",
        "print",
        "OptionalTextOutputArgumentCollection.java",
        line,
    );
    let _scope = CallerScope::enter(&[
        Site::new("org.broadinstitute.hellbender.engine.GATKTool", "doWork", "GATKTool.java", 1130),
        caller,
    ]);
    crate::user_exception::file_error(
        env,
        "org/broadinstitute/hellbender/exceptions/UserException$CouldNotCreateOutputFile",
        message,
        cause,
        print(62),
        print(64),
    )
}
