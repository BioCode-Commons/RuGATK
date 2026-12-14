//! AnnotatedIntervalCodec() uses the release's default properties resource.
use crate::{reference_types::{text, HtsResult}, xsv_codec};
use jni::{objects::JObject, JNIEnv};

pub(crate) fn new<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    let contents = include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/annotated_region_default.config"
    ));
    let file = crate::resource::getResourceContentsAsFile(env, contents)?;
    Ok(env.call_method(file, "toPath", "()Ljava/nio/file/Path;", &[])?.l()?)
}

#[allow(non_snake_case)]
pub(crate) fn canDecode(
    env: &mut JNIEnv,
    config: &JObject,
    path: &JObject,
    uri: &str,
) -> HtsResult<Option<xsv_codec::Config>> {
    if ![".seg", ".maf", ".maf.annotated"].iter().any(|s| uri.ends_with(s)) {
        return Ok(None);
    }
    let location = env.call_method(config, "toUri", "()Ljava/net/URI;", &[])?.l()?;
    let name = text(env, &location, "toString")?;
    let Some(properties) = xsv_codec::getAndValidateConfigFileContentsOnPath(env, config, &name)? else {
        return Ok(None);
    };
    if !xsv_codec::validateInputFileCanBeRead(env, path)? {
        return Ok(None);
    }
    xsv_codec::Config::from_properties(env, &properties, path).map(Some)
}
