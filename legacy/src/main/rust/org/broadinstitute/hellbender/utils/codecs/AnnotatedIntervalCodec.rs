//! AnnotatedIntervalCodec() uses the release's default properties resource.
use crate::{reference_types::HtsResult, xsv_codec::Config};
use jni::{objects::JObject, JNIEnv};
pub(crate) fn config(env: &mut JNIEnv, path: &JObject) -> HtsResult<Config> {
    let contents=include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/annotated_region_default.config"));
    let bytes = env.byte_array_from_slice(contents)?;
    let input = env.new_object("java/io/ByteArrayInputStream", "([B)V", &[(&bytes).into()])?;
    let properties = env.new_object("java/util/Properties", "()V", &[])?;
    env.call_method(
        &properties,
        "load",
        "(Ljava/io/InputStream;)V",
        &[(&input).into()],
    )?;
    Config::from_properties(env, &properties, path)
}
