//! Scope the log threshold to a native command on the calling thread.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::main_program::ToolUsage;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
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

fn parseVerbosity(value: &str) -> HtsResult<LogLevel> {
    Ok(match value {
        "ERROR" => LogLevel::Error,
        "WARNING" => LogLevel::Warning,
        "INFO" => LogLevel::Info,
        "DEBUG" => LogLevel::Debug,
        v => return Err(Failure(1, format!("Argument verbosity has a bad value: {v}. '{v}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))),
    })
}

pub(crate) fn withVerbosity<T>(
    value: Option<&str>,
    run: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<T> {
    let level = parseVerbosity(value.unwrap_or("INFO"))?;
    struct Restore(LogLevel);
    impl Drop for Restore {
        fn drop(&mut self) {
            VERBOSITY.set(self.0);
        }
    }
    let _restore = Restore(VERBOSITY.replace(level));
    run()
}
pub(crate) fn debugEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Debug
}
pub(crate) fn infoEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Info
}
pub(crate) fn warnEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Warning
}

/// The local file utilities extend CommandLineProgram directly, without
/// GATKTool's interval, reference, read or plugin arguments.
pub(crate) fn runFileCommand(
    args: &[impl AsRef<std::ffi::OsStr>],
    fields: &[Spec<'static>],
    usage: ToolUsage,
    name: &str,
    status: crate::tool_status::ToolStatus,
    doWork: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> std::process::ExitCode {
    runFileCommandWithSetup(
        args, fields, usage, Some((name, status)), |_| Ok(()), |args, ()| doWork(args),
    )
}

/// Bind typed arguments before checking required options, and keep the
/// objects for doWork. Stable commands have no tool-status warning.
pub(crate) fn runFileCommandWithSetup<T>(
    args: &[impl AsRef<std::ffi::OsStr>],
    fields: &[Spec<'static>],
    usage: ToolUsage,
    warning: Option<(&str, crate::tool_status::ToolStatus)>,
    bind: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    doWork: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> std::process::ExitCode {
    const COMMON: &[Spec<'static>] = &[
        Spec::new("tmp-dir", "", false, false).taggable(),
        Spec::new("verbosity", "", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    ];
    // Barclay binds typed fields before checking for missing arguments.
    // Let the shared parser resolve help, version, tags and argument files,
    // then check required scalar fields in their declaration order below.
    let mut specs = Vec::with_capacity(fields.len() + COMMON.len());
    for mut spec in fields.iter().copied() {
        spec.required = false;
        specs.push(spec);
    }
    specs.extend_from_slice(COMMON);
    crate::queryname_sam::run_cli_with_usage(
        args, &specs, crate::gkl_bgzf::Level::Launcher, Some(usage),
        |args| {
            let state = bind(args).inspect_err(|_| usage.print_parse_error_usage())?;
            let retries = bindFileArguments(args, fields)
                .inspect_err(|_| usage.print_parse_error_usage())?;
            if args.get("verbosity") == Some("null") {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            Ok((state, retries))
        },
        |args, _, (state, retries)| {
            // BucketUtils sets its defaults after temporary directory checks,
            // including for purely local inputs.
            if retries.is_some_and(|value| value < 0) {
                return Err(Failure(3, "java.lang.IllegalArgumentException: maxRetries must be >= 0".into()));
            }
            if let Some((name, status)) = warning.filter(|_| args.get("verbosity") != Some("ERROR")) {
                crate::tool_status::warnOnToolStatus(name, status);
            }
            doWork(args, state)
        },
    )
}

pub(crate) fn bindFileArguments(args: &ParsedArguments<'_>, fields: &[Spec<'_>]) -> HtsResult<Option<i32>> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    if let Some(level) = args.get("verbosity").filter(|&v| v != "null") {
        parseVerbosity(level)?;
    }
    let retries = match args.get("gcs-max-retries") {
        None => None,
        Some("null") => return Err(Failure(1, "Illegal argument value: Argument 'gcs-retries/gcs-max-retries' is not a nullable argument type.".into())),
        Some(raw) => Some(parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument gcs-max-retries has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
        )))?),
    };
    for field in fields {
        if field.required && !args.has(field.name) {
            let name = field.name;
            return Err(Failure(1, format!("Argument {name} was missing: Argument '{name}' is required")));
        }
    }
    Ok(retries)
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
    usage: ToolUsage,
    verbosity: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    let logger = match usage {
        ToolUsage::GroundTruthReadsBuilder => "GroundTruthReadsBuilder",
        ToolUsage::FlowPairHMMAlignReadsToHaplotypes => "FlowPairHMMAlignReadsToHaplotypes",
        ToolUsage::MergeMutect2CallsWithMC3 => "MergeMutect2CallsWithMC3",
        #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
        ToolUsage::FilterAlignmentArtifacts => "FilterAlignmentArtifacts",
        ToolUsage::CompareIntervalLists => "CompareIntervalLists",
        ToolUsage::CountBasesInReference => "CountBasesInReference",
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        ToolUsage::HtsgetReader => "HtsgetReader",
        ToolUsage::GetSampleName => "GetSampleName",
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        ToolUsage::DownsampleByDuplicateSet => "DownsampleByDuplicateSet",
        ToolUsage::PrintReadsHeader => "PrintReadsHeader",
        #[cfg(feature = "preview-cloud-tools")]
        ToolUsage::ParallelCopyGCSDirectoryIntoHDFSSpark => "ParallelCopyGCSDirectoryIntoHDFSSpark",
        #[cfg(feature = "preview-cloud-tools")]
        ToolUsage::FuncotatorDataSourceDownloader => "FuncotatorDataSourceDownloader",
        ToolUsage::PrintBGZFBlockInformation => "PrintBGZFBlockInformation",
        ToolUsage::IndexFeatureFile => "IndexFeatureFile",
        ToolUsage::ConvertHeaderlessHadoopBamShardToBam => "ConvertHeaderlessHadoopBamShardToBam",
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
