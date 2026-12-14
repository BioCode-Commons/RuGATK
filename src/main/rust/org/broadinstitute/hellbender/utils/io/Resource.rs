//! GATK 4.7.0.0 Resource, for resources bundled into the native executable.
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};

/// Resource.getResourceContentsAsFile(String), with the resource resolved at build time.
#[allow(non_snake_case)]
pub(crate) fn getResourceContentsAsFile<'j>(
    env: &mut JNIEnv<'j>,
    contents: &[u8],
) -> HtsResult<JObject<'j>> {
    let file = crate::io_utils::createTempFile(env, "tmp_read_resource_", ".config")?;
    let bytes = env.byte_array_from_slice(contents)?;
    let input = env.new_object("java/io/ByteArrayInputStream", "([B)V", &[(&bytes).into()])?;
    env.call_static_method(
        "org/apache/commons/io/FileUtils",
        "copyInputStreamToFile",
        "(Ljava/io/InputStream;Ljava/io/File;)V",
        &[(&input).into(), (&file).into()],
    )?;
    Ok(file)
}
