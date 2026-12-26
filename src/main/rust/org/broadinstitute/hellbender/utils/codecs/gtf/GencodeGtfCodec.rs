//! Header selection and version-specific validation from GencodeGtfCodec.
pub(crate) fn validateHeader(header: &[String]) -> Option<i32> {
    let prefixes = [
        "##description:",
        "##provider: GENCODE",
        "##contact: gencode",
        "##format: gtf",
        "##date:",
    ];
    if header.len() != prefixes.len()
        || !header
            .iter()
            .zip(prefixes)
            .all(|(line, prefix)| line.starts_with(prefix))
    {
        return None;
    }
    header[0].match_indices("version ").find_map(|(i, word)| {
        let s = &header[0][i + word.len()..];
        let n = s.bytes().take_while(u8::is_ascii_digit).count();
        s[..n].parse().ok()
    })
}

#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{text, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
/// GencodeGtfCodec.passesFileNameCheck and AbstractGtfCodec.canDecode.
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn canDecode(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    let base = env
        .call_method(path, "getFileName", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let name = env
        .call_method(base, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    let name = text(env, &name, "toLowerCase")?;
    if !name.starts_with("gencode") || !name.ends_with(".gtf") {
        return Ok(false);
    }
    Ok(validateHeader(&readHeaderPrefix(env, path, |s| s.starts_with("##"))?).is_some())
}

#[cfg(feature = "htsjdk-jni")]
pub(super) fn readHeaderPrefix(
    env: &mut JNIEnv,
    path: &JObject,
    is_comment: impl Fn(&str) -> bool,
) -> HtsResult<Vec<String>> {
    let opts = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    let input = env
        .call_static_method(
            "java/nio/file/Files",
            "newInputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
            &[path.into(), (&opts).into()],
        )?
        .l()?;
    let reader = env.new_object(
        "java/io/InputStreamReader",
        "(Ljava/io/InputStream;)V",
        &[(&input).into()],
    )?;
    let buffer = env.new_object(
        "java/io/BufferedReader",
        "(Ljava/io/Reader;)V",
        &[(&reader).into()],
    )?;
    let mut prefix = Vec::new();
    for _ in 0..100 {
        let obj = JString::from(
            env.call_method(&buffer, "readLine", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        if obj.is_null() {
            break;
        }
        let line: String = env.get_string(&obj)?.into();
        env.delete_local_ref(obj)?;
        if !is_comment(&line) {
            break;
        }
        prefix.push(line);
    }
    env.call_method(buffer, "close", "()V", &[])?;
    Ok(prefix)
}
