//! IOUtils archive operations used for read-orientation prior tables.
//! The prior writer produces regular files. This is not a general tar installer.
#![allow(non_snake_case)]
use super::DeleteRecursivelyOnExitPathHook;
use crate::{
    java_stack_trace::{self, AtJavaSite, Site},
    record_table::finish,
    reference_types::{exception_if, text, DetailedFailure, Failure, HtsResult},
    user_exception,
};
use jni::{objects::JObject, JNIEnv};
const FILES: &str = "java/nio/file/Files";
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.io.IOUtils",
        method,
        "IOUtils.java",
        line,
    )
}
fn wrap(
    env: &mut JNIEnv,
    message: String,
    class: &'static str,
    cause: &JObject,
    location: Site,
    callers: &[Site],
) -> HtsResult<Failure> {
    let detail = env.new_string(&message)?;
    let wrapper = java_stack_trace::wrap_native_cause(env, cause, &detail, class, location)?;
    let trace = java_stack_trace::diagnostic(env, wrapper, callers);
    Ok(DetailedFailure(2, message, Some(trace.1)))
}
fn normalize<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_method(path, "normalize", "()Ljava/nio/file/Path;", &[])?
        .l()?)
}
pub(crate) fn createTempDir<'j>(
    env: &mut JNIEnv<'j>,
    prefix: &str,
    hook: &mut DeleteRecursivelyOnExitPathHook<'j>,
) -> HtsResult<JObject<'j>> {
    let result = (|| {
        let prefix = env.new_string(prefix)?;
        let attrs =
            env.new_object_array(0, "java/nio/file/attribute/FileAttribute", JObject::null())?;
        let path = env
            .call_static_method(
                FILES,
                "createTempDirectory",
                "(Ljava/lang/String;[Ljava/nio/file/attribute/FileAttribute;)Ljava/nio/file/Path;",
                &[(&prefix).into(), (&attrs).into()],
            )
            .at_pending(env, site("createTempDir", 89))?
            .l()?;
        let path = normalize(env, &path)?;
        hook.add(env, &path)?;
        Ok(env
            .call_method(path, "toFile", "()Ljava/io/File;", &[])?
            .l()?)
    })();
    if result.is_err() {
        let mut cause = exception_if(env, "java/io/IOException")?;
        if cause.is_none() {
            cause = exception_if(env, "java/lang/SecurityException")?;
        }
        if let Some(cause) = cause {
            let key = env.new_string("java.io.tmpdir")?;
            let root = env
                .call_static_method(
                    "java/lang/System",
                    "getProperty",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into()],
                )?
                .l()?;
            let dir = text(env, &root, "toString")?;
            let reason = text(env, &cause, "getMessage")?;
            let msg = format!(
                "Failure working with the tmp directory {dir}. Try changing the tmp dir with with --{} on the command line.  Exact error was {reason}",
                crate::standard_argument_definitions::TMP_DIR_NAME
            );
            return Err(wrap(
                env,
                msg,
                user_exception::BadTempDir::CLASS,
                &cause,
                site("createTempDir", 93),
                &[],
            )?);
        }
    }
    result
}
fn uri(env: &mut JNIEnv, path: &JObject) -> HtsResult<String> {
    let uri = env
        .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    text(env, &uri, "toString")
}
fn close(env: &mut JNIEnv, stream: &JObject) -> HtsResult<()> {
    env.call_method(stream, "close", "()V", &[])?;
    Ok(())
}
fn stream<'j>(
    env: &mut JNIEnv<'j>,
    input: &JObject,
    kind: &str,
    line: i32,
    body: impl FnOnce(&mut JNIEnv<'j>, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    let stream = env
        .new_object(kind, "(Ljava/io/InputStream;)V", &[input.into()])
        .at_pending(env, site("extractTarGz", line))?;
    let result = body(env, &stream);
    finish(env, result, |env| close(env, &stream))
}
pub(crate) fn extractTarGzWithInfo(
    env: &mut JNIEnv,
    archive: &JObject,
    dest: &JObject,
    info: &mut impl FnMut(&mut JNIEnv, &str) -> HtsResult<()>,
    callers: &[Site],
) -> HtsResult<()> {
    let source = uri(env, archive)?;
    info(env, &format!("Extracting data from archive: {source}"))?;
    let result = (|| {
        let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
        let input = env
            .call_static_method(
                FILES,
                "newInputStream",
                "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
                &[archive.into(), (&options).into()],
            )
            .at_pending(env, site("extractTarGz", 450))?
            .l()?;
        let result = stream(
            env,
            &input,
            "java/io/BufferedInputStream",
            451,
            |env, buffer| {
                stream(
                    env,
                    buffer,
                    "org/apache/commons/compress/compressors/gzip/GzipCompressorInputStream",
                    452,
                    |env, gzip| {
                        stream(
                            env,
                            gzip,
                            "org/apache/commons/compress/archivers/tar/TarArchiveInputStream",
                            453,
                            |env, tar| {
                                extractFilesFromArchiveStream(env, tar, archive, dest, info)
                                    .at_pending(env, site("extractTarGz", 455))
                            },
                        )
                    },
                )
            },
        );
        finish(env, result, |env| close(env, &input))
    })();
    if result.is_err() {
        if let Some(cause) = exception_if(env, "java/io/IOException")? {
            let msg = format!("Could not extract data from: {}", uri(env, archive)?);
            return Err(wrap(
                env,
                msg,
                user_exception::CLASS,
                &cause,
                site("extractTarGz", 458),
                &[&[site("extractTarGz", 434)][..], callers].concat(),
            )?);
        }
    }
    result
}
fn extractFilesFromArchiveStream(
    env: &mut JNIEnv,
    tar: &JObject,
    archive: &JObject,
    dest: &JObject,
    info: &mut impl FnMut(&mut JNIEnv, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    loop {
        let entry = env
            .call_method(
                tar,
                "getNextEntry",
                "()Lorg/apache/commons/compress/archivers/tar/TarArchiveEntry;",
                &[],
            )
            .at_pending(env, site("extractFilesFromArchiveStream", 471))?
            .l()?;
        if entry.is_null() {
            return Ok(());
        }
        let entry = env.auto_local(entry);
        env.with_local_frame(38, |env| {
            extract_entry(env, tar, archive, dest, &entry, info)
        })?;
    }
}

fn extract_entry(
    env: &mut JNIEnv,
    tar: &JObject,
    archive: &JObject,
    dest: &JObject,
    entry: &JObject,
    info: &mut impl FnMut(&mut JNIEnv, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    let name = text(env, entry, "getName")?;
    info(env, &format!("Extracting file: {name}"))?;
    if !env
        .call_method(
            tar,
            "canReadEntryData",
            "(Lorg/apache/commons/compress/archivers/ArchiveEntry;)Z",
            &[entry.into()],
        )?
        .z()?
    {
        return Err(Failure(
            2,
            format!(
                "Could not read data from archive file({}): {name}",
                uri(env, archive)?
            ),
        )
        .with_java_trace(
            user_exception::CLASS,
            &[
                site("extractFilesFromArchiveStream", 477),
                site("extractTarGz", 455),
                site("extractTarGz", 434),
            ],
        ));
    }
    let name = env.new_string(name)?;
    let raw = env
        .call_method(
            dest,
            "resolve",
            "(Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&name).into()],
        )?
        .l()?;
    let output = normalize(env, &raw)?;
    // All prior tables are ordinary files under a private, fresh directory.
    // Never install a link, FIFO or an entry outside the registered cleanup root.
    let inside = env
        .call_method(
            &output,
            "startsWith",
            "(Ljava/nio/file/Path;)Z",
            &[dest.into()],
        )?
        .z()?;
    let directory = env.call_method(entry, "isDirectory", "()Z", &[])?.z()?;
    if !inside
        || env.call_method(entry, "isLink", "()Z", &[])?.z()?
        || env.call_method(entry, "isSymbolicLink", "()Z", &[])?.z()?
        || env.call_method(entry, "isFIFO", "()Z", &[])?.z()?
        || (!directory && !env.call_method(entry, "isFile", "()Z", &[])?.z()?)
    {
        return Err(Failure(
            2,
            format!(
                "Cannot extract file from tar.gz (unknown type): {}",
                text(env, entry, "toString")?
            ),
        ));
    }
    let links = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    if env
        .call_static_method(
            FILES,
            "exists",
            "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
            &[(&output).into(), (&links).into()],
        )?
        .z()?
    {
        return Err(Failure(
            2,
            format!("Output destination already exists: {}", uri(env, &output)?),
        ));
    }
    let parent = if directory {
        env.new_local_ref(&output)?
    } else {
        env.call_method(&output, "getParent", "()Ljava/nio/file/Path;", &[])?
            .l()?
    };
    let attrs =
        env.new_object_array(0, "java/nio/file/attribute/FileAttribute", JObject::null())?;
    env.call_static_method(
        FILES,
        "createDirectories",
        "(Ljava/nio/file/Path;[Ljava/nio/file/attribute/FileAttribute;)Ljava/nio/file/Path;",
        &[(&parent).into(), (&attrs).into()],
    )
    .at_pending(
        env,
        site(
            "extractFilesFromArchiveStream",
            if directory { 486 } else { 490 },
        ),
    )?;
    if directory {
        return Ok(());
    }
    let create = env
        .get_static_field(
            "java/nio/file/StandardOpenOption",
            "CREATE_NEW",
            "Ljava/nio/file/StandardOpenOption;",
        )?
        .l()?;
    let options = env.new_object_array(1, "java/nio/file/OpenOption", create)?;
    let out = env
        .call_static_method(
            FILES,
            "newOutputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/OutputStream;",
            &[(&output).into(), (&options).into()],
        )
        .at_pending(env, site("extractFilesFromArchiveStream", 522))?
        .l()?;
    let result = env
        .call_static_method(
            "org/apache/commons/io/IOUtils",
            "copy",
            "(Ljava/io/InputStream;Ljava/io/OutputStream;)I",
            &[tar.into(), (&out).into()],
        )
        .at_pending(env, site("extractFilesFromArchiveStream", 523))
        .map(|_| ());
    finish(env, result, |env| close(env, &out))
}

pub(crate) fn urlEncode(env: &mut JNIEnv, name: &str) -> HtsResult<String> {
    let name = env.new_string(name)?;
    let utf8 = env.new_string("UTF-8")?;
    let encoded = env
        .call_static_method(
            "java/net/URLEncoder",
            "encode",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&name).into(), (&utf8).into()],
        )?
        .l()?;
    text(env, &encoded, "toString")
}

pub(crate) fn writeTarGz(
    env: &mut JNIEnv,
    name: &str,
    files: &jni::objects::JObjectArray,
) -> HtsResult<()> {
    const TAR: &str = "org/apache/commons/compress/archivers/tar/TarArchiveOutputStream";
    let path = env.new_string(name)?;
    let file = env
        .new_object(
            "java/io/FileOutputStream",
            "(Ljava/lang/String;)V",
            &[(&path).into()],
        )
        .at_pending(env, site("writeTarGz", 535))?;
    let gzip = env
        .new_object(
            "org/apache/commons/compress/compressors/gzip/GzipCompressorOutputStream",
            "(Ljava/io/OutputStream;)V",
            &[(&file).into()],
        )
        .at_pending(env, site("writeTarGz", 535))?;
    let tar = env
        .new_object(TAR, "(Ljava/io/OutputStream;)V", &[(&gzip).into()])
        .at_pending(env, site("writeTarGz", 535))?;
    let result = (|| {
        for (method, field) in [
            ("setBigNumberMode", "BIGNUMBER_STAR"),
            ("setLongFileMode", "LONGFILE_GNU"),
        ] {
            let mode = env.get_static_field(TAR, field, "I")?.i()?;
            env.call_method(&tar, method, "(I)V", &[mode.into()])?;
        }
        env.call_method(
            &tar,
            "setAddPaxHeadersForNonAsciiNames",
            "(Z)V",
            &[true.into()],
        )?;
        addFiles(env, &tar, files, ".").at_pending(env, site("writeTarGz", 542))
    })();
    finish(env, result, |env| close(env, &tar))
}

fn addFiles(
    env: &mut JNIEnv,
    out: &JObject,
    files: &jni::objects::JObjectArray,
    dir: &str,
) -> HtsResult<()> {
    for i in 0..env.get_array_length(files)? {
        env.with_local_frame(16, |env| {
            let child = env.get_object_array_element(files, i)?;
            addToTar(env, out, &child, dir)
        })?;
    }
    Ok(())
}
fn addToTar(env: &mut JNIEnv, out: &JObject, file: &JObject, dir: &str) -> HtsResult<()> {
    let separator = env
        .get_static_field("java/io/File", "separator", "Ljava/lang/String;")?
        .l()?;
    let name = text(env, file, "getName")?;
    let entry = format!("{dir}{}{name}", text(env, &separator, "toString")?);
    if env.call_method(file, "isFile", "()Z", &[])?.z()? {
        let label = env.new_string(entry)?;
        let item = env.new_object(
            "org/apache/commons/compress/archivers/tar/TarArchiveEntry",
            "(Ljava/io/File;Ljava/lang/String;)V",
            &[file.into(), (&label).into()],
        )?;
        env.call_method(
            out,
            "putArchiveEntry",
            "(Lorg/apache/commons/compress/archivers/tar/TarArchiveEntry;)V",
            &[(&item).into()],
        )?;
        let input = env.new_object(
            "java/io/FileInputStream",
            "(Ljava/io/File;)V",
            &[file.into()],
        )?;
        let result = env
            .call_static_method(
                "org/apache/commons/io/IOUtils",
                "copy",
                "(Ljava/io/InputStream;Ljava/io/OutputStream;)I",
                &[(&input).into(), out.into()],
            )
            .at_pending(env, site("addToTar", 552))
            .map(|_| ());
        finish(env, result, |env| close(env, &input))?;
        env.call_method(out, "closeArchiveEntry", "()V", &[])?;
    } else if env.call_method(file, "isDirectory", "()Z", &[])?.z()? {
        let children = env
            .call_method(file, "listFiles", "()[Ljava/io/File;", &[])?
            .l()?;
        if !children.is_null() {
            addFiles(env, out, &children.into(), &entry)?;
        }
    } else {
        let stdout = env
            .get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?
            .l()?;
        let msg = env.new_string(format!("{name} is not supported"))?;
        env.call_method(stdout, "println", "(Ljava/lang/String;)V", &[(&msg).into()])?;
    }
    Ok(())
}
