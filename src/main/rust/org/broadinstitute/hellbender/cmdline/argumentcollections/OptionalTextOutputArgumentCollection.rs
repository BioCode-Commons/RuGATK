//! OptionalTextOutputArgumentCollection.print(Object) overwrites the supplied output.
use crate::reference_types::{hts_path, nio, text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn print(env: &mut JNIEnv, raw: Option<&str>, value: &str) -> HtsResult<()> {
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
                return Err(Failure(2, text(env, &hts, "toString")?));
            }
            Err(Failure(3, text(env, &err, "toString")?))
        }
        Err(error) => Err(error.into()),
    }
}
