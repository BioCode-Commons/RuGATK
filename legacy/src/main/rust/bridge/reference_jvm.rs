//! Strict reference I/O uses only the SHA-locked classes extracted from the GATK release.
#[path = "pinned_jvm.rs"]
pub(super) mod pinned_jvm;

use jni::{
    errors::{Error, Result as JniResult},
    objects::{JObject, JString},
    InitArgsBuilder, JNIEnv, JNIVersion, JavaVM,
};
use std::{
    env,
    path::{Path, PathBuf},
};

pub(crate) fn nio_path<'l>(env: &mut JNIEnv<'l>, name: &str) -> JniResult<JObject<'l>> {
    let rest = env.new_object_array(0, "java/lang/String", JObject::null())?;
    let name = env.new_string(name)?;
    env.call_static_method(
        "java/nio/file/Path",
        "of",
        "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
        &[(&name).into(), (&rest).into()],
    )?
    .l()
}

pub(crate) fn diagnostic(env: &mut JNIEnv, error: Error) -> String {
    if !matches!(error, Error::JavaException) {
        return error.to_string();
    }
    let detail = (|| -> JniResult<String> {
        let pending = env.exception_occurred()?;
        env.exception_clear()?;
        let message = JString::from(
            env.call_method(&pending, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let text: String = env.get_string(&message)?.into();
        Ok(text)
    })();
    detail.unwrap_or_else(|e| e.to_string())
}

pub(crate) const RELEASE_LOCK: &str = concat!(
    include_str!("reference-release.sha256"),
    include_str!("read-release.sha256")
);

fn classpath(lock: &str) -> Result<String, String> {
    if let Some(dir) = env::var_os("RUGATK_REFERENCE_HTSJDK_DIR") {
        return pinned_jvm::verified_classpath(Path::new(&dir), lock);
    }
    let location = match env::var_os("RUGATK_BRIDGE_JAR") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe().map_err(|e| e.to_string())?,
    };
    let dir = location
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    pinned_jvm::verified_classpath(dir, lock)
}

pub(crate) fn with_jvm<T>(
    use_env: impl FnOnce(&mut JNIEnv) -> Result<T, String>,
) -> Result<T, String> {
    with_dependencies(RELEASE_LOCK, use_env)
}

pub(crate) fn with_dependencies<T>(
    lock: &str,
    use_env: impl FnOnce(&mut JNIEnv) -> Result<T, String>,
) -> Result<T, String> {
    with_tool_dependencies(lock, true, use_env)
}

/// Argument-aware tools defer compression until after setting the logging level.
pub(crate) fn with_tool_dependencies<T>(
    lock: &str,
    initialize_compression: bool,
    use_env: impl FnOnce(&mut JNIEnv) -> Result<T, String>,
) -> Result<T, String> {
    let classpath = classpath(lock)?;
    let vm = create_jvm(&classpath)?;
    let result = if initialize_compression {
        in_verified_jvm(&vm, &classpath, use_env)
    } else {
        with_verified_classpath(&vm, &classpath, use_env)
    };
    // This worker owns the VM. The callback returns owned data and its JNI
    // attachment and local references have all been dropped before shutdown.
    let shutdown = unsafe { vm.destroy() }.map_err(|e| e.to_string());
    let value = result?;
    shutdown?;
    Ok(value)
}

pub(crate) fn create_jvm(classpath: &str) -> Result<JavaVM, String> {
    let option = format!("-Djava.class.path={classpath}");
    let init = pinned_jvm::launcher_options(
        InitArgsBuilder::new()
            .version(JNIVersion::V8)
            .option("-Dsamjdk.use_async_io_read_samtools=false")
            .option("-Dsamjdk.use_async_io_write_samtools=true")
            .option("-Dsamjdk.use_async_io_write_tribble=false")
            .option("-Dsamjdk.compression_level=2"),
    )?
    .option(&option)
    .build()
    .map_err(|e| e.to_string())?;
    JavaVM::new(init).map_err(|e| e.to_string())
}

pub(crate) fn in_verified_jvm<T>(
    jvm: &JavaVM,
    classpath: &str,
    use_env: impl FnOnce(&mut JNIEnv) -> Result<T, String>,
) -> Result<T, String> {
    with_verified_classpath(jvm, classpath, |env| {
        instanceMainPostParseArgs(env).map_err(|e| diagnostic(env, e))?;
        use_env(env)
    })
}
pub(crate) fn with_verified_classpath<T>(
    jvm: &JavaVM,
    classpath: &str,
    use_env: impl FnOnce(&mut JNIEnv) -> Result<T, String>,
) -> Result<T, String> {
    let mut env = jvm.attach_current_thread().map_err(|e| e.to_string())?;
    let key = env
        .new_string("java.class.path")
        .map_err(|e| e.to_string())?;
    let actual = env
        .call_static_method(
            "java/lang/System",
            "getProperty",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )
        .and_then(|s| s.l())
        .map_err(|e| diagnostic(&mut env, e))?;
    let actual: String = env
        .get_string(&JString::from(actual))
        .map_err(|e| e.to_string())?
        .into();
    if actual != classpath {
        return Err("JVM classpath differs from the verified HTSJDK classpath".into());
    }
    use_env(&mut env)
}

#[allow(non_snake_case)]
fn instanceMainPostParseArgs(env: &mut JNIEnv) -> JniResult<()> {
    let deflater = env.new_object("com/intel/gkl/compression/IntelDeflaterFactory", "()V", &[])?;
    env.call_static_method(
        "htsjdk/samtools/util/BlockCompressedOutputStream",
        "setDefaultDeflaterFactory",
        "(Lhtsjdk/samtools/util/zip/DeflaterFactory;)V",
        &[(&deflater).into()],
    )?;
    let inflater = env.new_object("com/intel/gkl/compression/IntelInflaterFactory", "()V", &[])?;
    env.call_static_method(
        "htsjdk/samtools/util/BlockGunzipper",
        "setDefaultInflaterFactory",
        "(Lhtsjdk/samtools/util/zip/InflaterFactory;)V",
        &[(&inflater).into()],
    )?;
    Ok(())
}
