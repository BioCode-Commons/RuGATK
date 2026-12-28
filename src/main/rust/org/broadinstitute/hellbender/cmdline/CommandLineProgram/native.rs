//! Scope the log threshold to a native command on the calling thread.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::cell::Cell;

#[derive(Clone, Copy, PartialEq, PartialOrd)]
enum LogLevel {
    Error,
    Warning,
    Info,
    Debug,
}
thread_local! {
    static VERBOSITY: Cell<LogLevel> = const { Cell::new(LogLevel::Info) };
}

pub(crate) fn withVerbosity<T>(
    value: Option<&str>,
    run: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<T> {
    let level = match value.unwrap_or("INFO") {
        "ERROR" => LogLevel::Error,
        "WARNING" => LogLevel::Warning,
        "INFO" => LogLevel::Info,
        "DEBUG" => LogLevel::Debug,
        v => return Err(Failure(1, format!("Argument verbosity has a bad value: {v}. '{v}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))),
    };
    struct Restore(LogLevel);
    impl Drop for Restore {
        fn drop(&mut self) {
            VERBOSITY.set(self.0);
        }
    }
    let _restore = Restore(VERBOSITY.replace(level));
    run()
}
pub(crate) fn infoEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Info
}
pub(crate) fn warnEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Warning
}

/// CommandLineProgram.instanceMainPostParseArgs checks the explicit temporary
/// path before startup. Use the filesystem access check, without creating
/// missing directories or probing a path by writing a file into it.
pub(crate) fn checkTempDir(value: Option<&str>) -> HtsResult<()> {
    checkedTempPath(value).map(|_| ())
}

/// Preserve CommandLineProgram's distinction between the path checked by the
/// filesystem and the value subsequently stored in java.io.tmpdir.
pub(crate) fn checkedTempPath(value: Option<&str>) -> HtsResult<Option<std::path::PathBuf>> {
    checkedTempPathWithLogger(value, None)
}

pub(crate) fn checkedReadToolTempPath(
    value: Option<&str>,
    usage: crate::main_program::ToolUsage,
    verbosity: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    use crate::main_program::ToolUsage;
    let logger = match usage {
        ToolUsage::MergeMutect2CallsWithMC3 => "MergeMutect2CallsWithMC3",
        ToolUsage::CompareIntervalLists => "CompareIntervalLists",
        ToolUsage::CountBasesInReference => "CountBasesInReference",
        ToolUsage::GetSampleName => "GetSampleName",
        ToolUsage::PrintReadsHeader => "PrintReadsHeader",
        _ => return checkedTempPath(value),
    };
    let warn = matches!(verbosity, None | Some("DEBUG" | "INFO" | "WARNING"));
    checkedTempPathWithLogger(value, warn.then_some(logger))
}

fn checkedTempPathWithLogger(
    value: Option<&str>,
    logger: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    let Some(raw) = value else {
        return Ok(None);
    };
    let source = HtsPath::new(raw).map_err(|e| Failure(2, e.to_string()))?;
    let path = source.toPath().map_err(|e| Failure(2, e.to_string()))?;
    if let Err(err) = checkReadWrite(path) {
        let reason = match err.kind() {
            std::io::ErrorKind::NotFound | std::io::ErrorKind::PermissionDenied =>
                "should exist and have read/write access".to_owned(),
            // NIO attaches the checked path to FileSystemException.getMessage().
            std::io::ErrorKind::NotADirectory => format!("{}: Not a directory", path.display()),
            _ => err.to_string(),
        };
        // Java File.getAbsolutePath includes the current directory
        // even when the path does not exist and cannot be canonicalized.
        let absolute = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir().map_err(|e| Failure(2, e.to_string()))?.join(path)
        };
        return Err(Failure(2, format!(
            "Failure working with the tmp directory {}. Try changing the tmp dir with with --tmp-dir on the command line.  Exact error was {reason}",
            absolute.display()
        )));
    }
    // A regular file can pass checkAccess but cannot contain the POSIX
    // executable probe. createTempFile fails before assigning tempFilePath,
    // so the Java finally block also warns when deleteIfExists receives null.
    if let Some(source) = logger.filter(|_| cfg!(unix) && path.is_file()) {
        crate::gatk_annotation_plugin_native::warning(source, format_args!(concat!(
            "Cannot create executable files within the configured temporary directory. It is possible ",
            "this user does not have the proper permissions to execute files within this directory. ",
            "This can cause issues for some GATK tools. You can specify a different directory using ",
            "--tmp-dir"
        )));
        crate::gatk_annotation_plugin_native::warning(
            source, format_args!("Failed to delete temp file for testing temp dir"),
        );
    }
    // IOUtils.getAbsolutePathWithoutFileProtocol strips only the prefix of
    // Path.toAbsolutePath().toUri(). Percent escapes stay in the property.
    let local = HtsPath::new(&path.to_string_lossy()).map_err(|e| Failure(2, e.to_string()))?;
    let uri = local.getURI();
    Ok(Some(std::path::PathBuf::from(uri.strip_prefix("file://").unwrap_or(uri))))
}

#[cfg(unix)]
fn checkReadWrite(path: &std::path::Path) -> std::io::Result<()> {
    use std::ffi::{c_char, c_int, CString};
    use std::os::unix::ffi::OsStrExt;
    unsafe extern "C" {
        fn access(path: *const c_char, mode: c_int) -> c_int;
    }
    const R_OK: c_int = 4;
    const W_OK: c_int = 2;
    let name = CString::new(path.as_os_str().as_bytes())?;
    // SAFETY: name owns a NUL-terminated path for the duration of access.
    if unsafe { access(name.as_ptr(), R_OK | W_OK) } == 0 {
        Ok(())
    } else {
        Err(std::io::Error::last_os_error())
    }
}

#[cfg(not(unix))]
fn checkReadWrite(path: &std::path::Path) -> std::io::Result<()> {
    if path.metadata()?.permissions().readonly() {
        return Err(std::io::ErrorKind::PermissionDenied.into());
    }
    Ok(())
}
