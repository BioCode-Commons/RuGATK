//! Verified HTSJDK and Intel GKL dependencies used by the local ReadWalker.
use crate::reference_jvm::pinned_jvm;
use crate::reference_types::{pending, Failure, HtsResult};
use jni::JNIEnv;
use std::{env, path::PathBuf};
static VM: std::sync::Mutex<Option<std::sync::Arc<jni::JavaVM>>> = std::sync::Mutex::new(None);
fn dependency_directory() -> HtsResult<PathBuf> {
    if env::var_os("RUGATK_IO").is_some_and(|m| m != "htsjdk") {
        return Err("RUGATK_IO must be htsjdk for the production backend".into());
    }
    let dir = match env::var_os("RUGATK_READ_HTSJDK_DIR") {
        Some(d) => PathBuf::from(d),
        None => {
            let mut file = env::var_os("RUGATK_BRIDGE_JAR")
                .map(PathBuf::from)
                .unwrap_or(env::current_exe().map_err(|e| e.to_string())?);
            file.pop();
            if file.as_os_str().is_empty() {
                file.push(".")
            }
            file
        }
    };
    Ok(dir)
}

pub(crate) fn with_jvm<T>(use_env: impl FnOnce(&mut JNIEnv) -> HtsResult<T>) -> HtsResult<T> {
    with_read_runtime(false, |env, _| use_env(env))
}
pub(crate) fn with_header_jvm<T>(
    use_env: impl FnOnce(&mut JNIEnv) -> HtsResult<T>,
) -> HtsResult<T> {
    with_read_runtime(true, |env, _| use_env(env))
}
/// Report whether the embedding caller had already attached the current thread to HotSpot.
pub(crate) fn with_command_jvm<T>(
    use_env: impl FnOnce(&mut JNIEnv, bool) -> HtsResult<T>,
) -> HtsResult<T> {
    with_read_runtime(true, use_env)
}
fn with_read_runtime<T>(
    header: bool,
    use_env: impl FnOnce(&mut JNIEnv, bool) -> HtsResult<T>,
) -> HtsResult<T> {
    let dir = dependency_directory()?;
    let lock = if header || dir.join("rugatk-cloud-dependencies.jar").is_file() {
        concat!(
            include_str!("reference-release.sha256"),
            include_str!("read-release.sha256"),
            include_str!("header-release.sha256"),
            include_str!("cloud-release.sha256")
        )
    } else {
        crate::reference_jvm::RELEASE_LOCK
    };
    let classpath = pinned_jvm::verified_classpath(&dir, lock)?;
    // Public library callers may run several tools in succession on the same HotSpot VM.
    let jvm = {
        let mut slot = VM.lock().map_err(|e| e.to_string())?;
        if slot.is_none() {
            *slot = Some(std::sync::Arc::new(crate::reference_jvm::create_jvm(
                &classpath,
            )?))
        }
        slot.as_ref().expect("VM initialized").clone()
    };
    let already_attached = match jvm.get_env() {
        Ok(_) => true,
        Err(jni::errors::Error::JniCall(jni::errors::JniError::ThreadDetached)) => false,
        Err(error) => return Err(error.into()),
    };
    if header {
        crate::reference_jvm::with_verified_classpath(&jvm, &classpath, |env| {
            Ok(use_env(env, already_attached).map_err(|e| pending(env, e)))
        })
        .map_err(|e| Failure(1, e))?
    } else {
        with_env(&jvm, &classpath, |env| use_env(env, already_attached))
    }
}

/// Only the dedicated gatk-feature-index process uses this VM. Destroying it
/// runs JDK shutdown hooks, including GKL's deleteOnExit for the extracted .so.
pub(crate) fn with_feature_index_jvm<T>(
    use_env: impl FnOnce(&mut JNIEnv) -> HtsResult<T>,
) -> HtsResult<T> {
    let classpath = pinned_jvm::verified_classpath(
        &dependency_directory()?,
        concat!(
            include_str!("reference-release.sha256"),
            include_str!("read-release.sha256"),
            include_str!("header-release.sha256"),
            include_str!("cloud-release.sha256"),
            include_str!("feature-release.sha256")
        ),
    )?;
    let vm = crate::reference_jvm::create_jvm(&classpath)?;
    let result = crate::reference_jvm::with_verified_classpath(&vm, &classpath, |env| {
        Ok(use_env(env).map_err(|error| pending(env, error)))
    })
    .map_err(|e| Failure(1, e))
    .and_then(|out| out);
    // The worker owns this VM. The callback returns owned Rust data, all JNI
    // guards are dropped, and the worker has no other attached Rust threads.
    let shutdown = unsafe { vm.destroy() }.map_err(|e| Failure(3, e.to_string()));
    let value = result?;
    shutdown?;
    Ok(value)
}
fn with_env<T>(
    jvm: &jni::JavaVM,
    classpath: &str,
    use_env: impl FnOnce(&mut JNIEnv) -> HtsResult<T>,
) -> HtsResult<T> {
    crate::reference_jvm::in_verified_jvm(jvm, classpath, |env| {
        Ok(use_env(env).map_err(|e| pending(env, e)))
    })
    .map_err(|e| Failure(1, e))?
}

/// Destroy the CLI-owned read VM after all JNI attachment guards and Rust values have dropped.
///
/// # Safety
/// Only the native executable may call this on termination. No pending caller can attach to this VM.
pub(crate) unsafe fn shutdown_cli_vm() -> HtsResult<()> {
    let mut slot = VM.lock().map_err(|e| e.to_string())?;
    let Some(owned) = slot.take() else {
        return Ok(());
    };
    match std::sync::Arc::try_unwrap(owned) {
        Ok(vm) => unsafe { vm.destroy() }.map_err(|e| Failure(3, e.to_string())),
        Err(borrowed) => {
            *slot = Some(borrowed);
            Err(Failure(
                3,
                "Cannot destroy a read JVM that is still in use".into(),
            ))
        }
    }
}
