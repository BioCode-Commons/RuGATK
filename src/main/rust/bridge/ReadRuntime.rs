//! Verified HTSJDK and Intel GKL dependencies used by the local ReadWalker.
use crate::reference_jvm::pinned_jvm;
use crate::reference_types::{pending, Failure, HtsResult};
use jni::JNIEnv;
use std::{env, path::PathBuf};
pub(crate) fn with_jvm<T>(use_env: impl FnOnce(&mut JNIEnv) -> HtsResult<T>) -> HtsResult<T> {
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
    let classpath = pinned_jvm::verified_classpath(&dir, crate::reference_jvm::RELEASE_LOCK)?;
    // HotSpot permits one VM per process. Public library callers may run several tools in succession.
    static VM: std::sync::Mutex<Option<std::sync::Arc<jni::JavaVM>>> = std::sync::Mutex::new(None);
    let jvm = {
        let mut slot = VM.lock().map_err(|e| e.to_string())?;
        if slot.is_none() {
            *slot = Some(std::sync::Arc::new(crate::reference_jvm::create_jvm(
                &classpath,
            )?))
        }
        slot.as_ref().expect("VM initialized").clone()
    };
    crate::reference_jvm::in_verified_jvm(&jvm, &classpath, |env| {
        Ok(use_env(env).map_err(|e| pending(env, e)))
    })
    .map_err(|e| Failure(1, e))?
}
