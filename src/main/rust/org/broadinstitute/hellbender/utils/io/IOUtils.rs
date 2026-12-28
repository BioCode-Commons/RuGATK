//! Write complete local output artifacts before replacing any destination.
use std::{
    fs::{self, File},
    io::ErrorKind,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

struct Pending {
    target: PathBuf,
    temp: PathBuf,
    replaced: bool,
    backed_up: bool,
}

impl Drop for Pending {
    fn drop(&mut self) {
        // Preserve the backup if restoring an old file failed.
        if !self.backed_up {
            let _ = fs::remove_dir_all(&self.temp);
        }
    }
}

fn target_path(path: &Path) -> Result<PathBuf, String> {
    match fs::symlink_metadata(path) {
        Ok(_) => {
            let target = fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?;
            if !target.is_file() {
                return Err(format!(
                    "expected a regular output file: {}",
                    path.display()
                ));
            }
            Ok(target)
        }
        Err(e) if e.kind() == ErrorKind::NotFound => {
            let name = path.file_name().ok_or("missing output file name")?;
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Ok(fs::canonicalize(parent)
                .map_err(|e| format!("{}: {e}", parent.display()))?
                .join(name))
        }
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

fn same_file(left: &Path, right: &Path) -> bool {
    if left == right {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(a), Ok(b)) = (fs::metadata(left), fs::metadata(right)) {
            return a.dev() == b.dev() && a.ino() == b.ino();
        }
    }
    false
}

pub(crate) fn write_output_paths<F>(
    paths: &[&Path],
    inputs: &[PathBuf],
    write: F,
) -> Result<(), String>
where
    F: FnOnce(&[PathBuf]) -> Result<(), String>,
{
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let mut stages: Vec<Pending> = Vec::new();
    let mut staged_paths = Vec::new();
    for &path in paths {
        let target = target_path(path)?;
        if inputs.iter().any(|p| same_file(&target, p))
            || stages.iter().any(|s| same_file(&target, &s.target))
        {
            return Err(format!(
                "input or output paths overlap at {}",
                path.display()
            ));
        }
        let temp = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let candidate = target.with_file_name(format!(".rugatk-{}-{id}", std::process::id()));
            match fs::create_dir(&candidate) {
                Ok(()) => break candidate,
                Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("{}: {e}", candidate.display())),
            }
        };
        let stage = Pending {
            target,
            temp,
            replaced: false,
            backed_up: false,
        };
        let new_path = stage.temp.join("new");
        File::create(&new_path).map_err(|e| e.to_string())?;
        if stage.target.exists() {
            File::options()
                .write(true)
                .open(&stage.target)
                .map_err(|e| e.to_string())?;
            let permissions = fs::metadata(&stage.target)
                .map_err(|e| e.to_string())?
                .permissions();
            fs::set_permissions(&new_path, permissions).map_err(|e| e.to_string())?;
        }
        staged_paths.push(new_path);
        stages.push(stage);
    }
    write(&staged_paths)?;
    let install = (|| -> std::io::Result<()> {
        for stage in &mut stages {
            if stage.target.exists() {
                fs::rename(&stage.target, stage.temp.join("old"))?;
                stage.backed_up = true;
            }
            fs::rename(stage.temp.join("new"), &stage.target)?;
            stage.replaced = true;
        }
        Ok(())
    })();
    if let Err(error) = install {
        for stage in stages.iter_mut().rev() {
            if stage.backed_up {
                if fs::rename(stage.temp.join("old"), &stage.target).is_ok() {
                    stage.backed_up = false;
                }
            } else if stage.replaced {
                let _ = fs::remove_file(&stage.target);
            }
        }
        return Err(format!("could not publish output: {error}"));
    }
    for stage in &mut stages {
        stage.backed_up = false;
    }
    Ok(())
}

/// Local subset of IOUtils.getPath. A scheme-less name is a literal
/// filesystem path, including any percent signs. Only a file URI is decoded.
#[cfg(feature = "native-genomicsdb")]
#[allow(non_snake_case)]
pub(crate) fn getLocalPath(raw: &str) -> std::io::Result<std::borrow::Cow<'_, str>> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    use std::{borrow::Cow, io};
    let Some((scheme, _)) = raw.split_once(':') else {
        return Ok(Cow::Borrowed(raw));
    };
    if scheme.contains('/') {
        return Ok(Cow::Borrowed(raw));
    }
    if !scheme.eq_ignore_ascii_case("file") {
        return Err(io::Error::new(io::ErrorKind::Unsupported, "Expected a local file path"));
    }
    let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
    let parsed = HtsPath::new(raw).map_err(|e| invalid(e.getMessage()))?;
    // HtsPath can fall back to a literal filename on malformed URI syntax.
    // A file: argument must never be redirected to a relative file this way.
    if parsed.getURI() != raw {
        return Err(invalid("Malformed local file URI"));
    }
    let path = parsed.toPath().map_err(|e| invalid(e.getMessage()))?;
    if !path.is_absolute() {
        return Err(invalid("URI is not hierarchical"));
    }
    let name = path.to_str().ok_or_else(|| invalid("Non-UTF8 local file URI"))?;
    Ok(Cow::Owned(name.to_owned()))
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn getPath<'j>(
    env: &mut jni::JNIEnv<'j>,
    value: &str,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::reference_types::{exception_if, text, Failure};
    use jni::objects::JObject;
    let input = env.new_string(value)?;
    let empty = env.new_object_array(0, "java/lang/String", JObject::null())?;
    let from_string = |env: &mut jni::JNIEnv<'j>| {
        Ok(env
            .call_static_method(
                "java/nio/file/Paths",
                "get",
                "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&input).into(), (&empty).into()],
            )?
            .l()?)
    };
    let uri = match env.call_static_method(
        "java/net/URI",
        "create",
        "(Ljava/lang/String;)Ljava/net/URI;",
        &[(&input).into()],
    ) {
        Ok(uri) => uri.l()?,
        Err(e) => {
            if exception_if(env, "java/lang/IllegalArgumentException")?.is_some() {
                return from_string(env);
            }
            return Err(e.into());
        }
    };
    let scheme = env
        .call_method(&uri, "getScheme", "()Ljava/lang/String;", &[])?
        .l()?;
    if scheme.is_null() {
        return from_string(env);
    }
    if text(env, &scheme, "toString")? == "gs" {
        return crate::bucket_utils::getPathOnGcs(env, value);
    }
    match env.call_static_method(
        "java/nio/file/Paths",
        "get",
        "(Ljava/net/URI;)Ljava/nio/file/Path;",
        &[(&uri).into()],
    ) {
        Ok(path) => Ok(path.l()?),
        Err(error) => {
            let Some(e) = exception_if(env, "java/nio/file/FileSystemNotFoundException")? else {
                return Err(error.into());
            };
            let thread = env
                .call_static_method(
                    "java/lang/Thread",
                    "currentThread",
                    "()Ljava/lang/Thread;",
                    &[],
                )?
                .l()?;
            let loader = env
                .call_method(
                    thread,
                    "getContextClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            if loader.is_null() {
                env.throw(jni::objects::JThrowable::from(e))?;
                return Err(error.into());
            }
            match new_file_system_path(env, &uri, &loader) {
                Ok(path) => Ok(path),
                Err(e) => {
                    if exception_if(env, "java/nio/file/ProviderNotFoundException")?.is_some() {
                        return from_string(env);
                    }
                    if exception_if(env, "java/io/IOException")?.is_some() {
                        return Err(Failure(2, format!("{value} is not a supported path")));
                    }
                    Err(e.into())
                }
            }
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn new_file_system_path<'j>(
    env: &mut jni::JNIEnv<'j>,
    uri: &jni::objects::JObject,
    loader: &jni::objects::JObject,
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    let map = env.new_object("java/util/HashMap", "()V", &[])?;
    let fs = env
        .call_static_method(
            "java/nio/file/FileSystems",
            "newFileSystem",
            "(Ljava/net/URI;Ljava/util/Map;Ljava/lang/ClassLoader;)Ljava/nio/file/FileSystem;",
            &[uri.into(), (&map).into(), loader.into()],
        )?
        .l()?;
    let provider = env
        .call_method(
            fs,
            "provider",
            "()Ljava/nio/file/spi/FileSystemProvider;",
            &[],
        )?
        .l()?;
    env.call_method(
        provider,
        "getPath",
        "(Ljava/net/URI;)Ljava/nio/file/Path;",
        &[uri.into()],
    )?
    .l()
}

/// IOUtils.getGenomicsDBPath as used by feature sources (case-sensitive URI scheme).
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn getGenomicsDBPath(path: &str) -> Option<&str> {
    let rest = path.strip_prefix("gendb")?;
    let (domain, tail) = rest.rsplit_once("://")?;
    if domain.is_empty() {
        Some(tail)
    } else if domain.starts_with('.') && domain.len() > 1 {
        rest.strip_prefix('.')
    } else {
        None
    }
}

/// Restore the GenomicsDB scheme around the workspace returned by getGenomicsDBPath.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn getAbsolutePathWithGenomicsDBURIScheme(
    env: &mut jni::JNIEnv,
    workspace: &str,
) -> crate::reference_types::HtsResult<String> {
    if workspace.contains("://") {
        return Ok(format!("gendb.{workspace}"));
    }
    let path = env.new_string(workspace)?;
    let file = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
    let absolute = crate::reference_types::text(env, &file, "getAbsolutePath")?;
    Ok(format!("gendb://{absolute}"))
}

/// IOUtils.createTempFile(String, String) uses the JDK's default temporary directory.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn createTempFile<'j>(
    env: &mut jni::JNIEnv<'j>,
    name: &str,
    extension: &str,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    createTempFileInDirectory(env, name, extension, &jni::objects::JObject::null())
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
fn createTempFileInDirectory<'j>(
    env: &mut jni::JNIEnv<'j>,
    name: &str,
    extension: &str,
    directory: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    let extension = if extension.starts_with('.') {
        extension.to_owned()
    } else {
        format!(".{extension}")
    };
    let prefix = env.new_string(name)?;
    let suffix = env.new_string(&extension)?;
    let file = env.call_static_method(
        "java/io/File",
        "createTempFile",
        "(Ljava/lang/String;Ljava/lang/String;Ljava/io/File;)Ljava/io/File;",
        &[(&prefix).into(), (&suffix).into(), directory.into()],
    )?.l()?;
    env.call_method(&file, "deleteOnExit", "()V", &[])?;
    let absolute = env.call_method(&file, "getAbsolutePath", "()Ljava/lang/String;", &[])?.l()?;
    // IOUtils registers both appended index names and the BAM replacement suffix.
    for ending in [".idx", ".tbi", ".bai", ".md5"] {
        let ending = env.new_string(ending)?;
        let path = env.call_method(
            &absolute, "concat", "(Ljava/lang/String;)Ljava/lang/String;", &[(&ending).into()],
        )?.l()?;
        let index = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
        env.call_method(index, "deleteOnExit", "()V", &[])?;
    }
    let pattern = env.new_string(format!("{extension}$"))?;
    let replacement = env.new_string(".bai")?;
    let path = env.call_method(
        absolute, "replaceAll", "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[(&pattern).into(), (&replacement).into()],
    )?.l()?;
    let index = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
    env.call_method(index, "deleteOnExit", "()V", &[])?;
    Ok(file)
}

/// GATK 4.7.0.0 IOUtils.getAbsolutePathWithoutFileProtocol(Path).
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn getAbsolutePathWithoutFileProtocol<'j>(
    env: &mut jni::JNIEnv<'j>,
    path: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JString<'j>> {
    let absolute = env.call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?.l()?;
    let uri = env.call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?.l()?;
    let name = env.call_method(uri, "toString", "()Ljava/lang/String;", &[])?.l()?;
    // Keep the original Java string, including any unpaired UTF-16 code units.
    let prefix = env.new_string("^file://")?;
    let empty = env.new_string("")?;
    Ok(env.call_method(
        name, "replaceFirst", "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[(&prefix).into(), (&empty).into()],
    )?.l()?.into())
}

#[cfg(feature = "htsjdk-jni")]
/// IOUtils.removeExtension(Path, List<String>) retains the first suffix match.
#[allow(non_snake_case)]
pub(crate) fn removeExtension<'j>(
    env: &mut jni::JNIEnv<'j>,
    path: &jni::objects::JObject,
    extensions: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    crate::utils::nonNull(path)?;
    crate::utils::nonNull(extensions)?;
    let pathString = env
        .call_method(path, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    let count = env.call_method(extensions, "size", "()I", &[])?.i()?;
    for i in 0..count {
        let ext = env
            .call_method(extensions, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;
        if env
            .call_method(
                &pathString,
                "endsWith",
                "(Ljava/lang/String;)Z",
                &[(&ext).into()],
            )?
            .z()?
        {
            let length = env.call_method(&pathString, "length", "()I", &[])?.i()?;
            let suffix = env.call_method(&ext, "length", "()I", &[])?.i()?;
            let prefix = env
                .call_method(
                    &pathString,
                    "substring",
                    "(II)Ljava/lang/String;",
                    &[0.into(), (length - suffix).into()],
                )?
                .l()?;
            let empty =
                env.new_object_array(0, "java/lang/String", jni::objects::JObject::null())?;
            return Ok(env
                .call_static_method(
                    "java/nio/file/Paths",
                    "get",
                    "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
                    &[(&prefix).into(), (&empty).into()],
                )?
                .l()?);
        }
    }
    Ok(env.new_local_ref(path)?)
}

/// The single-file use of IOUtils.canReadFile(File...).
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn canReadFile(
    env: &mut jni::JNIEnv,
    file: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<()> {
    use crate::{java_stack_trace::Site, reference_types::{text, Failure}};
    let site = |line| Site::new("org.broadinstitute.hellbender.utils.io.IOUtils", "canReadFile", "IOUtils.java", line);
    if file.is_null() {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Unexpected null file reference.".into())
            .at_runtime(&[Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643), site(884)]));
    }
    for (method, message, line) in [
        ("exists", "The input file does not exist.", 886),
        ("isFile", "The input file is not a regular file", 888),
        ("canRead", "The input file cannot be read.  Check the permissions.", 890),
    ] {
        if !env.call_method(file, method, "()Z", &[])?.z()? {
            let name = text(env, file, "getAbsolutePath")?;
            return Err(Failure(2, format!("Couldn't read file {name}. Error was: {message}"))
                .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile", &[site(line)]));
        }
    }
    Ok(())
}

/// IOUtils.assertFileIsReadable(Path), retaining the provider's absolute URI in errors.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn assertFileIsReadable(
    env: &mut jni::JNIEnv,
    path: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<()> {
    use crate::java_stack_trace::{CallerScope, Site};
    use crate::reference_types::{exception_if, text, Failure, HtsResult};
    const FILES: &str = "java/nio/file/Files";
    let site = |line| {
        Site::new(
            "org.broadinstitute.hellbender.utils.io.IOUtils",
            "assertFileIsReadable",
            "IOUtils.java",
            line,
        )
    };
    let message = |env: &mut jni::JNIEnv, reason: &str| -> HtsResult<String> {
        let absolute = env
            .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let uri = env
            .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
            .l()?;
        Ok(format!(
            "Couldn't read file {}. Error was: {reason}",
            text(env, &uri, "toString")?
        ))
    };
    let options =
        env.new_object_array(0, "java/nio/file/LinkOption", jni::objects::JObject::null())?;
    for (method, reason, line) in [
        ("exists", "It doesn't exist.", 839),
        ("isRegularFile", "It isn't a regular file", 842),
        (
            "isReadable",
            "It is not readable, check the file permissions",
            845,
        ),
    ] {
        let result = if method == "isReadable" {
            env.call_static_method(FILES, method, "(Ljava/nio/file/Path;)Z", &[path.into()])
        } else {
            env.call_static_method(
                FILES,
                method,
                "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
                &[path.into(), (&options).into()],
            )
        };
        match result.and_then(|v| v.z()) {
            Ok(true) => continue,
            Ok(false) => {
                let mut frames = vec![site(line)];
                frames.extend(CallerScope::frames());
                return Err(Failure(2, message(env, reason)?).with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
                    &frames,
                ));
            }
            Err(error) => {
                let Some(cause) = exception_if(env, "com/google/cloud/storage/StorageException")?
                else {
                    return Err(error.into());
                };
                let code = env.call_method(&cause, "getCode", "()I", &[])?.i()?;
                let detail = text(env, &cause, "getMessage")?;
                let description = message(env, &format!("{code}: {detail}"))?;
                return Err(crate::user_exception::file_error(
                    env,
                    "org/broadinstitute/hellbender/exceptions/UserException$CouldNotReadInputFile",
                    description,
                    &cause,
                    site(line - 1),
                    site(858),
                )?);
            }
        }
    }
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn appendPathToDir(
    env: &mut jni::JNIEnv,
    dir: &str,
    path: &str,
) -> crate::reference_types::HtsResult<String> {
    use crate::reference_types::text;
    if path.starts_with('/') {
        return Ok(path.to_owned());
    }
    let name = env.new_string(path)?;
    if ["gs://", "hdfs://", "http://", "https://", "file:"]
        .iter()
        .any(|prefix| dir.starts_with(prefix))
    {
        let root = getPath(env, dir)?;
        let child = env.call_method(
            root,
            "resolve",
            "(Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&name).into()],
        )?.l()?;
        let uri = env.call_method(child, "toUri", "()Ljava/net/URI;", &[])?.l()?;
        text(env, &uri, "toString")
    } else {
        let parent = env.new_string(dir)?;
        let file = env.new_object(
            "java/io/File",
            "(Ljava/lang/String;Ljava/lang/String;)V",
            &[(&parent).into(), (&name).into()],
        )?;
        text(env, &file, "getPath")
    }
}

/// IOUtils.assertPathsAreReadable(String...). Check in argument order.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn assertPathsAreReadable(
    env: &mut jni::JNIEnv,
    paths: &[&str],
) -> crate::reference_types::HtsResult<()> {
    use crate::java_stack_trace::{CallerScope, Site};
    let _scope = CallerScope::enter(&[Site::new(
        "org.broadinstitute.hellbender.utils.io.IOUtils",
        "assertPathsAreReadable",
        "IOUtils.java",
        870,
    )]);
    for raw in paths {
        env.with_local_frame(12, |env| {
            let path = getPath(env, raw)?;
            assertFileIsReadable(env, &path)
        })?;
    }
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
#[path = "DeleteRecursivelyOnExitPathHook.rs"]
mod delete_recursively_on_exit_path_hook;
#[cfg(feature = "htsjdk-jni")]
#[path = "IOUtils/archive.rs"]
mod archive;
#[cfg(feature = "gkl-bgzf")]
#[path = "IOUtils/extract.rs"]
mod extract;
#[cfg(feature = "gkl-bgzf")]
pub(crate) use extract::extractTarGz;
#[cfg(feature = "htsjdk-jni")]
pub(crate) use archive::{createTempDir, extractTarGzWithInfo, urlEncode, writeTarGz};
#[cfg(feature = "htsjdk-jni")]
pub(crate) use delete_recursively_on_exit_path_hook::DeleteRecursivelyOnExitPathHook;

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn makeReaderMaybeGzipped<'j>(
    env: &mut jni::JNIEnv<'j>,
    path: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::java_stack_trace::Site;
    use jni::objects::JObject;
    fn ioSite(method: &'static str, line: i32) -> Site {
        Site::new(
            "org.broadinstitute.hellbender.utils.io.IOUtils",
            method,
            "IOUtils.java",
            line,
        )
    }
    let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    let stream = env
        .call_static_method(
            "java/nio/file/Files",
            "newInputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
            &[path.into(), (&options).into()],
        )
        .map_err(|e| ioSite("makeReaderMaybeGzipped", 384).propagates(env, e))?
        .l()?;
    let buffered = env.new_object(
        "java/io/BufferedInputStream",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?;
    let zipped = {
        let name = env.call_method(path, "toString", "()Ljava/lang/String;", &[])?.l()?;
        let suffix = env.new_string(".gz")?;
        env.call_method(&name, "endsWith", "(Ljava/lang/String;)Z", &[(&suffix).into()])?.z()?
    };
    let stream = if zipped {
        let block = env
            .call_static_method(
                "htsjdk/samtools/util/BlockCompressedInputStream",
                "isValidFile",
                "(Ljava/io/InputStream;)Z",
                &[(&buffered).into()],
            )
            .map_err(|e| {
                let e = ioSite("makeZippedInputStream", 408).propagates(env, e);
                let e = ioSite("makeReaderMaybeGzipped", 395).propagates(env, e);
                ioSite("makeReaderMaybeGzipped", 386).propagates(env, e)
            })?
            .z()?;
        let class = if block {
            "htsjdk/samtools/util/BlockCompressedInputStream"
        } else {
            "java/util/zip/GZIPInputStream"
        };
        env.new_object(class, "(Ljava/io/InputStream;)V", &[(&buffered).into()])
            .map_err(|e| {
                let e = ioSite("makeZippedInputStream", if block { 409 } else { 411 })
                    .propagates(env, e);
                let e = ioSite("makeReaderMaybeGzipped", 395).propagates(env, e);
                ioSite("makeReaderMaybeGzipped", 386).propagates(env, e)
            })?
    } else {
        buffered
    };
    Ok(env.new_object(
        "java/io/InputStreamReader",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?)
}

/// Match GATKPath.hasExtension(".gz") and the JDK's default GZIPOutputStream.
/// Buffer formatted output before deflation so each field is not a separate
/// write to the compressor. Finish the trailer before reporting success.
#[cfg(feature = "gkl-bgzf")]
#[allow(non_snake_case)]
pub(crate) fn makePrintStreamMaybeGzipped(
    path: &Path,
    print: impl FnOnce(&mut std::io::BufWriter<&mut dyn std::io::Write>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    let compressed = path
        .file_name()
        .and_then(|s| s.as_encoded_bytes().last_chunk::<3>())
        .is_some_and(|s| s.eq_ignore_ascii_case(b".gz"));
    write_buffered_stream(path, compressed, print)
}

// Some callers test the suffix of the raw input string themselves.
#[cfg(feature = "jvm-free")]
pub(crate) fn write_buffered_stream(
    path: &Path,
    compressed: bool,
    print: impl FnOnce(&mut std::io::BufWriter<&mut dyn std::io::Write>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    use rupicard_zlib::gzip::GzipWriter;
    use std::io::{BufWriter, Write};
    let mut file = File::create(path)?;
    if compressed {
        let mut gzip = GzipWriter::new(file, -1)?;
        let mut buffer = BufWriter::with_capacity(65536, &mut gzip as &mut dyn Write);
        print(&mut buffer)?;
        buffer.flush()?;
        drop(buffer);
        gzip.finish()
    } else {
        let mut buffer = BufWriter::new(&mut file as &mut dyn Write);
        print(&mut buffer)?;
        buffer.flush()
    }
}
