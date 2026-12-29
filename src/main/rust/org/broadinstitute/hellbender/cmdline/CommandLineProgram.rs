//! Shared command-line validation and native command startup.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::logging_utils::{parseVerbosity, LoggingUtils};
pub(crate) use crate::logging_utils::{debugEnabled, infoEnabled, warnEnabled, withVerbosity};
use crate::main_program::ToolUsage;
use crate::queryname_sam::{withCommandLineStartup, withParsedArguments};
use crate::standard_argument_definitions as names;
use crate::user_exception::UserException;
use ruhtsjdk::htsjdk::samtools::util::LogLevel;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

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
    let level = match usage {
        ToolUsage::SplitCRAM | ToolUsage::DumpTabixIndex | ToolUsage::CreateHadoopBamSplittingIndex
        | ToolUsage::CompareIntervalLists => crate::gkl_bgzf::Level::Writer,
        _ => crate::gkl_bgzf::Level::Launcher,
    };
    crate::variant_walker::native::report(withParsedArguments(
        args, &specs, Some(usage), |args| {
            // Required checks are deferred until the typed fields are bound.
            // An explicit clear on a required list is itself a binding error,
            // even when the caller subsequently supplies another value.
            for field in fields.iter().filter(|f| f.collection && f.required && !f.taggable) {
                if args.occurrences().any(|(k, v)| k == field.name && v == Some("null")) {
                    usage.print_parse_error_usage();
                    let display = if field.short.is_empty() {
                        field.name.to_owned()
                    } else {
                        format!("{}/{}", field.short, field.name)
                    };
                    return Err(Failure(1, format!(r#"Non "null" value must be provided for '{display}'"#)));
                }
            }
            let state = bind(args).inspect_err(|_| usage.print_parse_error_usage())?;
            let (verbosity, retries) = bindFileOptions(args, fields)
                .inspect_err(|_| usage.print_parse_error_usage())?;
            // instanceMainPostParseArgs applies the validated level to the
            // reader library before checking the temporary directory.
            let verbosity = verbosity.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            LoggingUtils::setLoggingLevel(verbosity, || {
                withCommandLineStartup(args, level, Some(usage), |_| {
                    // BucketUtils sets its defaults after temporary directory checks.
                    if retries.is_some_and(|value| value < 0) {
                        return Err(Failure(3, "java.lang.IllegalArgumentException: maxRetries must be >= 0".into()));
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
    bindFileOptions(args, fields).map(|(_, retries)| retries)
}

fn bindFileOptions(
    args: &ParsedArguments<'_>,
    fields: &[Spec<'_>],
) -> HtsResult<(Option<LogLevel>, Option<i32>)> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let verbosity = match args.get(names::VERBOSITY_NAME) {
        None => Some(LogLevel::INFO),
        Some("null") => None,
        Some(level) => Some(parseVerbosity(level)?),
    };
    let retries = match args.get(names::NIO_MAX_REOPENS_LONG_NAME) {
        None => None,
        Some("null") => return Err(Failure(1, "Illegal argument value: Argument 'gcs-retries/gcs-max-retries' is not a nullable argument type.".into())),
        Some(raw) => Some(parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument gcs-max-retries has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
        )))?),
    };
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
    Ok((verbosity, retries))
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
    checkedTempPathWithLogger(value, warn.then_some(logger))
}

fn checkedTempPathWithLogger(
    value: Option<&str>,
    logger: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    use ruhtsjdk::htsjdk::io::HtsPath;
    let source = value.map(|raw| {
        HtsPath::new(raw).map_err(|_| crate::gatk_path::argumentFailure("tmp-dir", raw))
    }).transpose()?;
    checkedBoundTempPath(source.as_ref(), logger)
}

/// Tools that already constructed --tmp-dir during argument binding must
/// still defer provider access and permission checks until startup.
pub(crate) fn checkedBoundTempPath(
    source: Option<&ruhtsjdk::htsjdk::io::HtsPath>,
    logger: Option<&str>,
) -> HtsResult<Option<std::path::PathBuf>> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    let Some(source) = source else {
        return Ok(None);
    };
    // CommandLineProgram resolves the URI before the BadTempDir I/O handler.
    // A malformed file URI is therefore a runtime argument exception.
    let path = source.toPath().map_err(crate::gatk_path::inputPathFailure)?;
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
