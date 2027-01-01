//! Shared command-line validation and native command startup.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::logging_utils::{LoggingUtils, bindVerbosity, withBoundVerbosity};
pub(crate) use crate::logging_utils::{debugEnabled, infoEnabled, warnEnabled, withVerbosity};
use crate::main_program::ToolUsage;
use crate::queryname_sam::{withCommandLineStartup, withParsedArguments};
use crate::standard_argument_definitions as names;
use crate::user_exception::UserException;
use ruhtsjdk::htsjdk::samtools::util::LogLevel;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineException, ParsedArguments,
};

/// CommandLineProgram.instanceMainPostParseArgs constructs a StringHeader
/// before opening outputs. Check parsed operands, including argument files,
/// after help, version and argument errors have had their normal priority.
pub(crate) fn checkCommandLineHeader(args: &ParsedArguments<'_>) -> HtsResult<()> {
    if args.occurrences().any(|(_, value)| value.is_some_and(|s| s.contains('\n'))) {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Supplied String contains illegal character '\n'.".into(),
        ));
    }
    Ok(())
}

/// The startup banner reaches printSettings only after resolving the
/// local host. A lookup failure must not affect the command or its status.
#[cold]
pub(crate) fn logStartupConfigFields() {
    // As in the native startup banner, use the local kernel name only.
    // Keep logging when procfs is unavailable or the platform lacks it.
    #[cfg(target_os = "linux")]
    if let Ok(name) = std::fs::read_to_string("/proc/sys/kernel/hostname") {
        use std::net::ToSocketAddrs;
        let host = name.strip_suffix('\n').unwrap_or(&name);
        if !host.is_empty() && host != "localhost"
            && (host, 0).to_socket_addrs().ok().and_then(|mut ips| ips.next()).is_none()
        {
            return;
        }
    }
    crate::config_factory_native::logConfigFields();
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
    let level = match usage {
        ToolUsage::SplitCRAM | ToolUsage::DumpTabixIndex | ToolUsage::CreateHadoopBamSplittingIndex
        | ToolUsage::CompareIntervalLists => crate::gkl_bgzf::Level::Writer,
        _ => crate::gkl_bgzf::Level::Launcher,
    };
    runCommandWithSetup(args, fields, usage, level, warning, bind, doWork)
}

/// Share CommandLineProgram's field binding and startup order while letting
/// SAM writers select their existing compression scope.
pub(crate) fn runCommandWithSetup<T>(
    args: &[impl AsRef<std::ffi::OsStr>],
    fields: &[Spec<'static>],
    usage: ToolUsage,
    level: crate::gkl_bgzf::Level,
    warning: Option<(&str, crate::tool_status::ToolStatus)>,
    bind: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    doWork: impl FnOnce(&ParsedArguments<'_>, T) -> HtsResult<()>,
) -> std::process::ExitCode {
    const COMMON: &[Spec<'static>] = &[
        Spec::new(names::TMP_DIR_NAME, "", false, false).taggable(),
        // The upstream field declares the same long and short name.
        // Barclay retains both spellings in option diagnostics.
        Spec::new(names::VERBOSITY_NAME, names::VERBOSITY_NAME, false, false),
        Spec::new(names::QUIET_NAME, "", true, false),
        Spec::new(names::USE_JDK_DEFLATER_LONG_NAME, names::USE_JDK_DEFLATER_SHORT_NAME, true, false),
        Spec::new(names::USE_JDK_INFLATER_LONG_NAME, names::USE_JDK_INFLATER_SHORT_NAME, true, false),
        Spec::new(names::NIO_MAX_REOPENS_LONG_NAME, names::NIO_MAX_REOPENS_SHORT_NAME, false, false),
        Spec::new(names::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME, "", false, false),
        Spec::new(names::GATK_CONFIG_FILE_OPTION, "", false, false),
    ];
    // Barclay binds typed fields before checking for missing arguments.
    // Let the shared parser resolve help, version, tags and argument files,
    // then check required fields in their declaration order below.
    let file_help = usage.file_help_operands();
    let mut specs = Vec::with_capacity(fields.len() + COMMON.len() + usize::from(file_help));
    for mut spec in fields.iter().copied() {
        spec.required = false;
        specs.push(spec);
    }
    specs.extend_from_slice(COMMON);
    if file_help {
        // Keep explicit Boolean operands supplied by nested argument files
        // until ToolUsage checks OptionSet.valueOf, before binding any paths.
        specs.push(Spec::new("help", "h", true, true));
    }
    crate::variant_walker::native::report(withParsedArguments(
        args, &specs, Some(usage), |args| {
            // Required checks are deferred until the typed fields are bound.
            // An explicit clear on a required list is itself a binding error,
            // even when the caller subsequently supplies another value.
            for field in fields.iter().filter(|f| f.collection && f.required && !f.taggable) {
                if let Some((prior, _)) = args.clearedGroups(field.name).next() {
                    // A bad enum takes precedence in either argument order.
                    // This path always exits before bindFileOptions.
                    bindVerbosity(args.get(names::VERBOSITY_NAME))
                        .inspect_err(|_| usage.print_parse_error_usage())?;
                    let display = if field.short.is_empty() {
                        field.name.to_owned()
                    } else {
                        format!("{}/{}", field.short, field.name)
                    };
                    // Only the first clear is reached for a required argument.
                    // A list file counts as an operand even if it expanded to no items.
                    if !prior.is_empty() || args.originalCommandLineValues(field.name)
                        .next().is_some_and(|v| v != "null")
                    {
                        let suffix = format!(": {display}.");
                        if let Some(warning) = args.warnings.iter().find(|w| w.ends_with(&suffix)) {
                            eprintln!("WARN  NamedArgumentDefinition - {warning}");
                        }
                    }
                    usage.print_parse_error_usage();
                    return Err(Failure(1, format!(r#"Non "null" value must be provided for '{display}'"#)));
                }
            }
            let state = bind(args).inspect_err(|_| usage.print_parse_error_usage())?;
            let (verbosity, retries) = bindFileOptions(args)
                .inspect_err(|_| usage.print_parse_error_usage())?;
            // Required arguments are checked after Barclay resolves plugins.
            // Binding and explicit clear errors above still show the full help.
            checkRequiredFileArguments(args, fields).inspect_err(|_| {
                if matches!(usage, ToolUsage::Embedded(..)) {
                    usage.print_read_filter_usage(args);
                } else {
                    usage.print_parse_error_usage();
                }
            })?;
            // instanceMainPostParseArgs applies the validated level to the
            // reader library before checking the temporary directory.
            withBoundVerbosity(verbosity, || {
                withCommandLineStartup(args, level, Some(usage), |_| {
                    // BucketUtils sets its defaults after temporary directory checks.
                    if let Some(retries) = retries {
                        validateGcsMaxRetries(retries)?;
                    }
                    if let Some((name, status)) = warning.filter(|_| warnEnabled()) {
                        crate::tool_status::warnOnToolStatus(name, status);
                    }
                    doWork(args, state)
                })
            })
        },
    ))
}

#[cfg(feature = "preview-cloud-tools")]
pub(crate) fn bindFileArguments(args: &ParsedArguments<'_>, fields: &[Spec<'_>]) -> HtsResult<Option<i32>> {
    let (_, retries) = bindFileOptions(args)?;
    checkRequiredFileArguments(args, fields)?;
    Ok(retries)
}

/// BucketUtils validates the count only after the temporary directory check.
pub(crate) fn validateGcsMaxRetries(retries: i32) -> HtsResult<()> {
    if retries < 0 {
        return Err(Failure(3, "java.lang.IllegalArgumentException: maxRetries must be >= 0".into()));
    }
    Ok(())
}

pub(crate) fn bindGcsMaxRetries(
    args: &ParsedArguments<'_>,
) -> Result<Option<i32>, CommandLineException> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let Some(raw) = args.get(names::NIO_MAX_REOPENS_LONG_NAME) else {
        return Ok(None);
    };
    let bad_value = |message: String| CommandLineException {
        class_name: "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
        message,
    };
    if raw == "null" {
        return Err(bad_value(
            "Illegal argument value: Argument 'gcs-retries/gcs-max-retries' is not a nullable argument type.".into(),
        ));
    }
    parseInt(&JStr::from(raw)).map(Some).map_err(|_| bad_value(format!(
        "Argument gcs-max-retries has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))
}

fn bindFileOptions(args: &ParsedArguments<'_>) -> HtsResult<(Option<LogLevel>, Option<i32>)> {
    let verbosity = bindVerbosity(args.get(names::VERBOSITY_NAME))?;
    let retries = bindGcsMaxRetries(args).map_err(|error| Failure(1, error.message))?;
    Ok((verbosity, retries))
}

fn checkRequiredFileArguments(args: &ParsedArguments<'_>, fields: &[Spec<'_>]) -> HtsResult<()> {
    for field in fields.iter().filter(|field| field.required) {
        // An explicit null counts as a supplied scalar, but a required
        // collection cleared by null or an empty list needs another value.
        let missing = if field.collection {
            args.values(field.name).is_empty()
        } else {
            !args.has(field.name)
        };
        if missing {
            let name = field.name;
            return Err(Failure(1, format!("Argument {name} was missing: Argument '{name}' is required")));
        }
    }
    Ok(())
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
    let source = tempPathArgument(value)?;
    // Some tools check the path during binding, before required arguments
    // have been validated. Leave the startup probe to the bound command.
    validateTempPath(source.as_ref(), None)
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
        #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
        ToolUsage::FilterAlignmentArtifacts => "FilterAlignmentArtifacts",
        ToolUsage::CompareIntervalLists => "CompareIntervalLists",
        ToolUsage::CountBasesInReference => "CountBasesInReference",
        #[cfg(feature = "preview-file-tools")]
        ToolUsage::HtsgetReader => "HtsgetReader",
        ToolUsage::GetSampleName => "GetSampleName",
        #[cfg(feature = "preview-file-tools")]
        ToolUsage::DownsampleByDuplicateSet => "DownsampleByDuplicateSet",
        ToolUsage::PrintReadsHeader => "PrintReadsHeader",
        #[cfg(feature = "preview-cloud-tools")]
        ToolUsage::ParallelCopyGCSDirectoryIntoHDFSSpark => "ParallelCopyGCSDirectoryIntoHDFSSpark",
        #[cfg(feature = "preview-cloud-tools")]
        ToolUsage::FuncotatorDataSourceDownloader => "FuncotatorDataSourceDownloader",
        ToolUsage::PrintBGZFBlockInformation => "PrintBGZFBlockInformation",
        ToolUsage::DumpTabixIndex => "DumpTabixIndex",
        ToolUsage::PrintFileDiagnostics => "PrintFileDiagnostics",
        ToolUsage::CRAMIssue8768Detector => "CRAMIssue8768Detector",
        ToolUsage::SplitCRAM => "SplitCRAM",
        ToolUsage::CreateHadoopBamSplittingIndex => "CreateHadoopBamSplittingIndex",
        ToolUsage::GatherVcfsCloud => "GatherVcfsCloud",
        ToolUsage::IndexFeatureFile => "IndexFeatureFile",
        ToolUsage::ConvertHeaderlessHadoopBamShardToBam => "ConvertHeaderlessHadoopBamShardToBam",
        _ => return checkedTempPath(value),
    };
    let warn = matches!(verbosity, None | Some("DEBUG" | "INFO" | "WARNING"));
    let source = tempPathArgument(value)?;
    checkedBoundTempPath(source.as_ref(), warn.then_some(logger))
}

fn tempPathArgument(
    value: Option<&str>,
) -> HtsResult<Option<ruhtsjdk::htsjdk::io::HtsPath>> {
    use ruhtsjdk::htsjdk::io::HtsPath;
    value.map(|raw| {
        HtsPath::new(raw).map_err(|_| crate::gatk_path::argumentFailure("tmp-dir", raw))
    }).transpose()
}

/// Tools that already constructed --tmp-dir during argument binding must
/// still defer provider access and permission checks until startup.
pub(crate) fn checkedBoundTempPath(
    source: Option<&ruhtsjdk::htsjdk::io::HtsPath>,
    logger: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    validateTempPath(source, Some(Startup { logger }))
}

struct Startup<'a> {
    logger: Option<&'a str>,
}

fn validateTempPath(
    source: Option<&ruhtsjdk::htsjdk::io::HtsPath>,
    startup: Option<Startup<'_>>,
) -> HtsResult<Option<std::path::PathBuf>> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    // CommandLineProgram resolves the URI before the BadTempDir I/O handler.
    // A malformed file URI is therefore a runtime argument exception.
    let default;
    let path = match source {
        Some(source) => source.toPath().map_err(crate::gatk_path::inputPathFailure)?,
        None if startup.is_some() => {
            default = std::env::temp_dir();
            default.as_path()
        }
        None => return Ok(None),
    };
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
        return Err(UserException::BadTempDir(absolute.display(), reason));
    }
    #[cfg(unix)]
    if let Some(startup) = startup {
        tryToWriteAnExecutableFileAndWarnOnFailure(path, startup.logger);
    }
    // Keep the distinction between the default and a caller override for
    // native consumers, even though both directories must pass the checks.
    if source.is_none() {
        return Ok(None);
    }
    // IOUtils.getAbsolutePathWithoutFileProtocol strips only the prefix of
    // Path.toAbsolutePath().toUri(). Percent escapes stay in the property.
    let local = HtsPath::new(&path.to_string_lossy()).map_err(|e| Failure(2, e.to_string()))?;
    let uri = local.getURI();
    Ok(Some(std::path::PathBuf::from(uri.strip_prefix("file://").unwrap_or(uri))))
}

#[cfg(unix)]
fn tryToWriteAnExecutableFileAndWarnOnFailure(dir: &std::path::Path, logger: Option<&str>) {
    use std::collections::hash_map::RandomState;
    use std::fs::{self, OpenOptions, Permissions};
    use std::hash::BuildHasher;
    use std::io::ErrorKind;
    use std::os::unix::fs::{MetadataExt, OpenOptionsExt, PermissionsExt};

    const CREATE_FAILED: &str = concat!(
        "Cannot create executable files within the configured temporary directory. It is possible ",
        "this user does not have the proper permissions to execute files within this directory. ",
        "This can cause issues for some GATK tools. You can specify a different directory using ",
        "--tmp-dir"
    );
    const DELETE_FAILED: &str = "Failed to delete temp file for testing temp dir";
    const NOT_EXECUTABLE: &str = concat!(
        "User has permissions to create executable files within the configured temporary directory, ",
        "but cannot execute those files. It is possible the directory has been mounted using the ",
        "'noexec' flag. This can cause issues for some GATK tools. You can specify a different ",
        "directory using --tmp-dir"
    );
    let warn = |text: &str| {
        if let Some(name) = logger {
            LoggingUtils::logDuringParsing(LogLevel::WARNING, name, format_args!("{text}"));
        }
    };
    let mut options = OpenOptions::new();
    options.create_new(true).write(true).mode(0o600);
    let (path, file) = loop {
        let nonce = RandomState::new().hash_one(std::process::id());
        let path = dir.join(format!("gatk_exec_test{nonce}.tmp"));
        match options.open(&path) {
            Ok(file) => break (path, file),
            Err(err) if err.kind() == ErrorKind::AlreadyExists => continue,
            Err(_) => {
                // The reference also warns when finally tries to delete a
                // null path after createTempFile failed.
                warn(CREATE_FAILED);
                warn(DELETE_FAILED);
                return;
            }
        }
    };
    // Add only the execute bits, using the open handle. The file stays empty
    // and is never run. access(X_OK) accounts for a noexec mount.
    let owned = file.metadata();
    match &owned {
        Ok(meta) if file.set_permissions(Permissions::from_mode((meta.mode() & 0o777) | 0o111)).is_ok() => {
            const X_OK: i32 = 1;
            if checkAccess(&path, X_OK).is_err() {
                warn(NOT_EXECUTABLE);
            }
        }
        _ => warn(CREATE_FAILED),
    }
    // Avoid unlinking a different file if the directory entry was replaced.
    match (owned.or_else(|_| file.metadata()), path.symlink_metadata()) {
        (_, Err(e)) if e.kind() == ErrorKind::NotFound => {}
        (Ok(a), Ok(b)) if (a.dev(), a.ino()) == (b.dev(), b.ino()) => {
            if let Err(e) = fs::remove_file(&path) {
                if e.kind() != ErrorKind::NotFound {
                    warn(DELETE_FAILED);
                }
            }
        }
        _ => warn(DELETE_FAILED),
    }
}

#[cfg(unix)]
fn checkReadWrite(path: &std::path::Path) -> std::io::Result<()> {
    const R_OK: i32 = 4;
    const W_OK: i32 = 2;
    checkAccess(path, R_OK | W_OK)
}

#[cfg(unix)]
fn checkAccess(path: &std::path::Path, mode: std::ffi::c_int) -> std::io::Result<()> {
    use std::ffi::{c_char, c_int, CString};
    use std::os::unix::ffi::OsStrExt;
    unsafe extern "C" {
        fn access(path: *const c_char, mode: c_int) -> c_int;
    }
    let name = CString::new(path.as_os_str().as_bytes())?;
    // SAFETY: name owns a NUL-terminated path for the duration of access.
    if unsafe { access(name.as_ptr(), mode) } == 0 {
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
