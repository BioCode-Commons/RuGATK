//! Original file selection after CollectF1R2Counts archives are extracted.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::{
    objects::{JObject, JObjectArray},
    JNIEnv,
};
pub const ALT_TABLE_EXTENSION: &str = ".alt_table";
pub const ALT_HIST_EXTENSION: &str = ".alt_histogram";
pub const REF_HIST_EXTENSION: &str = ".ref_histogram";
pub(crate) fn pathEndsWith(env: &mut JNIEnv, file: &JObject, suffix: &str) -> HtsResult<bool> {
    env.with_local_frame(4, |env| {
        let path = env
            .call_method(file, "getAbsolutePath", "()Ljava/lang/String;", &[])?
            .l()?;
        let suffix = env.new_string(suffix)?;
        Ok(env
            .call_method(
                &path,
                "endsWith",
                "(Ljava/lang/String;)Z",
                &[(&suffix).into()],
            )?
            .z()?)
    })
}
fn matching<'j>(
    env: &mut JNIEnv<'j>,
    dir: &JObject,
    extension: &str,
) -> HtsResult<Vec<JObject<'j>>> {
    let files = env
        .call_method(dir, "listFiles", "()[Ljava/io/File;", &[])?
        .l()?;
    if files.is_null() {
        return Err(Failure(3, "java.lang.NullPointerException".into()));
    }
    let files = env.auto_local(JObjectArray::from(files));
    let mut result = Vec::new();
    for i in 0..env.get_array_length(&*files)? {
        let file = env.get_object_array_element(&*files, i)?;
        let file = env.auto_local(file);
        if pathEndsWith(env, &file, extension)? {
            result.push(file.forget());
        }
    }
    Ok(result)
}
pub fn getRefHistogramsFromExtractedTar<'j>(
    env: &mut JNIEnv<'j>,
    dir: &JObject,
) -> HtsResult<Vec<JObject<'j>>> {
    matching(env, dir, REF_HIST_EXTENSION)
}
pub fn getAltHistogramsFromExtractedTar<'j>(
    env: &mut JNIEnv<'j>,
    dir: &JObject,
) -> HtsResult<Vec<JObject<'j>>> {
    matching(env, dir, ALT_HIST_EXTENSION)
}
pub fn getAltTablesFromExtractedTar<'j>(
    env: &mut JNIEnv<'j>,
    dir: &JObject,
) -> HtsResult<Vec<JObject<'j>>> {
    matching(env, dir, ALT_TABLE_EXTENSION)
}
