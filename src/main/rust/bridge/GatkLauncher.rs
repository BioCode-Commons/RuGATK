//! Standalone counterpart of the gatk launcher. All tool work stays in gatk-rs.
#![allow(non_snake_case)]

use std::env;
use std::ffi::{OsStr, OsString};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, ExitStatus};

const HELP: &str = "
Usage
    gatk AnyTool toolArgs
    gatk --list
    gatk Tool --help

Launcher options
    --dry-run               Print the command without running it
    --spark-runner LOCAL    Use the local runner for Spark tools

Tool options
    --gatk-config-file PATH
    gatk SparkTool toolArgs -- --spark-master 'local[4]'
";

fn takeFlag(args: &mut Vec<OsString>, name: &str) -> bool {
    if let Some(i) = args.iter().position(|a| a == name) {
        args.remove(i);
        return true;
    }
    false
}

fn takeValueForArgument(args: &mut Vec<OsString>, name: &str) -> Result<Option<OsString>, String> {
    let Some(i) = args.iter().position(|a| a == name) else {
        return Ok(None);
    };
    if i + 1 == args.len() {
        return Err(format!("Argument: {name} requires a parameter"));
    }
    Ok(args.drain(i..i + 2).nth(1))
}

fn getSplitArgs(args: &mut Vec<OsString>) -> Result<Vec<OsString>, String> {
    let Some(i) = args.iter().position(|a| a == "--") else {
        return Ok(Vec::new());
    };
    let sparkArgs = args.split_off(i + 1);
    args.pop();
    if sparkArgs.iter().any(|a| a == "--") {
        return Err("Argument '--' must only be specified once".into());
    }
    Ok(sparkArgs)
}

fn launcherArguments(args: &mut Vec<OsString>) -> Result<bool, String> {
    for arg in args.iter() {
        let name = arg
            .as_encoded_bytes()
            .split(|&b| b == b'=')
            .next()
            .unwrap_or_default();
        if let Ok(name @ ("--java-options" | "--debug-port" | "--debug-suspend")) =
            std::str::from_utf8(name)
        {
            return Err(format!("Unsupported launcher option: {name}"));
        }
    }
    if args.len() == 1 && args[0] == "--list" {
        args[0] = "--help".into();
    }
    let dryRun = takeFlag(args, "--dry-run");
    let sparkRunner = takeValueForArgument(args, "--spark-runner")?;
    let sparkSubmitCommand = takeValueForArgument(args, "--spark-submit-command")?;
    let mut sparkArgs = getSplitArgs(args)?;
    if let Some(master) = takeValueForArgument(&mut sparkArgs, "--spark-master")? {
        args.push("--spark-master".into());
        args.push(master);
    }
    if sparkRunner.is_some_and(|v| v != "LOCAL")
        || sparkSubmitCommand.is_some()
        || !sparkArgs.is_empty()
    {
        return Err("Only local Spark execution is supported".into());
    }
    Ok(dryRun)
}

fn nativeProgram(launcher: &Path) -> PathBuf {
    if let Some(program) = env::var_os("RUGATK_BIN") {
        return PathBuf::from(program);
    }
    let name = format!("gatk-rs{}", env::consts::EXE_SUFFIX);
    launcher.with_file_name(name)
}

// Resolve bare overrides before checking identity, including PATH aliases.
fn executablePath(program: &Path) -> io::Result<PathBuf> {
    if program.file_name() == Some(program.as_os_str()) {
        let path = env::var_os("PATH").unwrap_or_else(|| "/bin:/usr/bin".into());
        let mut denied = false;
        for dir in env::split_paths(&path) {
            let candidate = dir.join(program);
            let Ok(meta) = candidate.metadata() else { continue };
            if !meta.is_file() {
                denied = true;
                continue;
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                if meta.permissions().mode() & 0o111 == 0 {
                    denied = true;
                    continue;
                }
            }
            return candidate.canonicalize();
        }
        #[cfg(unix)]
        return Err(io::Error::from_raw_os_error(if denied { 13 } else { 2 }));
        #[cfg(not(unix))]
        return Err(if denied {
            io::ErrorKind::PermissionDenied
        } else {
            io::ErrorKind::NotFound
        }.into());
    }
    program.canonicalize()
}

fn checkExecutable(launcher: &Path, target: &Path) -> io::Result<()> {
    #[cfg(unix)]
    let same = {
        use std::os::unix::fs::MetadataExt;
        let a = launcher.metadata()?;
        let b = target.metadata()?;
        if !b.is_file() || b.mode() & 0o111 == 0 {
            return Err(io::Error::from_raw_os_error(13));
        }
        (a.dev(), a.ino()) == (b.dev(), b.ino())
    };
    #[cfg(not(unix))]
    let same = launcher.canonicalize()? == target;
    if same {
        return Err(io::Error::other("RUGATK_BIN points to the gatk launcher itself"));
    }
    if target
        .file_stem()
        .and_then(OsStr::to_str)
        .is_some_and(|s| s.eq_ignore_ascii_case("java") || s.eq_ignore_ascii_case("javaw"))
    {
        return Err(io::Error::other("RUGATK_BIN must name the native gatk-rs executable"));
    }
    // Reject script wrappers before exec. On Linux an unrecognised text file
    // could otherwise reach the shell through the OS command search routine.
    #[cfg(unix)]
    {
        use std::io::Read;
        let mut prefix = [0; 4];
        std::fs::File::open(target)?.read_exact(&mut prefix)?;
        if prefix.starts_with(b"#!") || (cfg!(target_os = "linux") && &prefix != b"\x7fELF") {
            return Err(io::Error::other("RUGATK_BIN must name the native gatk-rs executable"));
        }
    }
    Ok(())
}

fn childExitCode(status: ExitStatus) -> ExitCode {
    if let Some(code) = status.code() {
        return ExitCode::from(code as u8);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        if let Some(signal) = status.signal() {
            // The Python launcher receives a negative subprocess return code.
            return ExitCode::from((-signal) as u8);
        }
    }
    ExitCode::FAILURE
}

fn runCommand(
    launcher: &Path,
    program: &Path,
    args: &[OsString],
    dryRun: bool,
) -> io::Result<ExitCode> {
    let show = |out: &mut dyn Write| -> io::Result<()> {
        out.write_all(b"    ")?;
        out.write_all(program.as_os_str().as_encoded_bytes())?;
        for arg in args {
            out.write_all(b" ")?;
            out.write_all(arg.as_encoded_bytes())?;
        }
        writeln!(out)
    };
    if dryRun {
        // Never dump the caller's environment, which may contain credentials.
        let mut out = io::stdout().lock();
        writeln!(out, "\nDry run:\n\n    Cmd:\n")?;
        show(&mut out)?;
        writeln!(out)?;
        return Ok(ExitCode::SUCCESS);
    }
    {
        let mut err = io::stderr().lock();
        writeln!(err, "\nRunning:")?;
        show(&mut err)?;
    }
    let target = executablePath(program)?;
    checkExecutable(launcher, &target)?;
    let status = Command::new(target)
        .args(args)
        .env("SUPPRESS_GCLOUD_CREDS_WARNING", "true")
        // Prevent a stale pre-migration binary from starting its compatibility runtime.
        .env("RUGATK_BACKEND", "jvm-free")
        .env_remove("RUGATK_LAUNCHER_JVM_OPTIONS")
        .status()?;
    Ok(childExitCode(status))
}

fn runGATK(mut args: Vec<OsString>) -> Result<ExitCode, String> {
    if args.is_empty() || (args.len() == 1 && (args[0] == "--help" || args[0] == "-h")) {
        print!("{HELP}");
        return Ok(ExitCode::SUCCESS);
    }
    let dryRun = launcherArguments(&mut args)?;
    let launcher = env::current_exe().map_err(|e| e.to_string())?;
    let program = nativeProgram(&launcher);
    runCommand(&launcher, &program, &args, dryRun).map_err(|e| {
        let cause = if let Some(n) = e.raw_os_error() {
            let text = e.to_string();
            let msg = text.strip_suffix(&format!(" (os error {n})")).unwrap_or(&text);
            format!("[Errno {n}] {msg}: '{}'", program.display())
        } else {
            e.to_string()
        };
        format!("Could not start the native RuGATK executable: {cause}")
    })
}

fn main() -> ExitCode {
    if env::var_os("RUGATK_BACKEND").is_some_and(|v| v != "rust" && v != "jvm-free") {
        eprintln!("Backend selection is unavailable. Unset RUGATK_BACKEND.");
        return ExitCode::FAILURE;
    }
    match runGATK(env::args_os().skip(1).collect()) {
        Ok(code) => code,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::from(3)
        }
    }
}
