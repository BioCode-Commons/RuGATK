//! Sequence dictionaries inferred from local Tribble or tabix feature indices.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{
    errors::{Error, Result as JniResult},
    objects::JObject,
    JNIEnv,
};

fn usable_index<'a>(env: &mut JNIEnv<'a>, index_name: &JObject) -> JniResult<JObject<'a>> {
    let index = env
        .call_static_method(
            "htsjdk/tribble/index/IndexFactory",
            "loadIndex",
            "(Ljava/lang/String;)Lhtsjdk/tribble/index/Index;",
            &[index_name.into()],
        )?
        .l()?;
    if env
        .call_method(&index, "isCurrentVersion", "()Z", &[])?
        .z()?
    {
        Ok(index)
    } else {
        Ok(JObject::null())
    }
}

fn loadTribbleIndex<'a>(env: &mut JNIEnv<'a>, path: &JObject) -> JniResult<JObject<'a>> {
    let index_path = env
        .call_static_method(
            "htsjdk/tribble/Tribble",
            "indexPath",
            "(Ljava/nio/file/Path;)Ljava/nio/file/Path;",
            &[path.into()],
        )?
        .l()?;
    if !env
        .call_static_method(
            "java/nio/file/Files",
            "isReadable",
            "(Ljava/nio/file/Path;)Z",
            &[(&index_path).into()],
        )?
        .z()?
    {
        return Ok(JObject::null());
    }
    let name = env
        .call_method(index_path, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    usable_index(env, &name)
}

fn loadTabixIndex<'a>(env: &mut JNIEnv<'a>, path: &JObject) -> JniResult<JObject<'a>> {
    let uri = env
        .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let name = env
        .call_method(uri, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    let component = env.new_object(
        "htsjdk/tribble/AbstractFeatureReader$ComponentMethods",
        "()V",
        &[],
    )?;
    if !env
        .call_method(
            component,
            "isTabix",
            "(Ljava/lang/String;Ljava/lang/String;)Z",
            &[(&name).into(), (&JObject::null()).into()],
        )?
        .z()?
    {
        return Ok(JObject::null());
    }
    let suffix = env
        .get_static_field(
            "htsjdk/samtools/util/FileExtensions",
            "TABIX_INDEX",
            "Ljava/lang/String;",
        )?
        .l()?;
    let index = env
        .call_static_method(
            "htsjdk/tribble/util/ParsingUtils",
            "appendToPath",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&name).into(), (&suffix).into()],
        )?
        .l()?;
    usable_index(env, &index)
}

fn ignore_index_exception<'a>(
    env: &mut JNIEnv<'a>,
    result: JniResult<JObject<'a>>,
    allow_io: bool,
) -> JniResult<JObject<'a>> {
    if !matches!(result, Err(Error::JavaException)) {
        return result;
    }
    let error = env.exception_occurred()?;
    env.exception_clear()?;
    if env.is_instance_of(&error, "java/lang/RuntimeException")?
        || (allow_io && env.is_instance_of(&error, "java/io/IOException")?)
    {
        return Ok(JObject::null());
    }
    env.throw(error)?;
    Err(Error::JavaException)
}

pub(crate) fn createSequenceDictionaryFromFeatureIndex<'a>(
    env: &mut JNIEnv<'a>,
    path: &JObject,
) -> HtsResult<JObject<'a>> {
    let loaded = loadTribbleIndex(env, path);
    let mut index = ignore_index_exception(env, loaded, false)?;
    if index.is_null() {
        let loaded = loadTabixIndex(env, path);
        index = ignore_index_exception(env, loaded, true)?;
    }
    if index.is_null() {
        return Ok(index);
    }
    let names = env
        .call_method(index, "getSequenceNames", "()Ljava/util/List;", &[])?
        .l()?;
    if names.is_null() {
        return Ok(JObject::null());
    }
    let n = env.call_method(&names, "size", "()I", &[])?.i()?;
    if n == 0 {
        return Ok(JObject::null());
    }
    let dict = env.new_object("htsjdk/samtools/SAMSequenceDictionary", "()V", &[])?;
    let unknown = env
        .get_static_field(
            "htsjdk/samtools/SAMSequenceRecord",
            "UNKNOWN_SEQUENCE_LENGTH",
            "I",
        )?
        .i()?;
    for i in 0..n {
        env.with_local_frame(8, |env| -> JniResult<()> {
            let name = env
                .call_method(&names, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let rec = env.new_object(
                "htsjdk/samtools/SAMSequenceRecord",
                "(Ljava/lang/String;I)V",
                &[(&name).into(), unknown.into()],
            )?;
            env.call_method(
                &dict,
                "addSequence",
                "(Lhtsjdk/samtools/SAMSequenceRecord;)V",
                &[(&rec).into()],
            )?;
            Ok(())
        })?;
    }
    Ok(dict)
}

pub(crate) fn isSequenceDictionaryFromIndex(env: &mut JNIEnv, dict: &JObject) -> HtsResult<bool> {
    let unknown = env
        .get_static_field(
            "htsjdk/samtools/SAMSequenceRecord",
            "UNKNOWN_SEQUENCE_LENGTH",
            "I",
        )?
        .i()?;
    Ok(crate::reference_types::get_sequences(env, dict)?
        .iter()
        .all(|(_, length)| *length == unknown))
}
