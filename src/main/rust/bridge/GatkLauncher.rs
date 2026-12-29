//! Standalone counterpart of the gatk launcher. All tool work stays in gatk-rs.
#![allow(non_snake_case)]

use std::env;
use std::ffi::{OsStr, OsString};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, ExitStatus};

// Keep upstream spacing, including trailing blanks, for the wrapper's own help.
const HELP: &str = concat!(
    "\n Usage template for all tools (uses --spark-runner LOCAL when used with a Spark tool)\n",
    "    gatk AnyTool toolArgs\n",
    "\n Usage template for Spark tools (will NOT work on non-Spark tools)\n",
    "    gatk SparkTool toolArgs  [ -- --spark-runner <LOCAL | SPARK | GCS> sparkArgs ]\n",
    "\n Getting help\n",
    "    gatk --list       Print the list of available tools\n",
    "\n    gatk Tool --help  Print help on a particular tool\n",
    "\n Configuration File Specification\n",
    "     --gatk-config-file                PATH/TO/GATK/PROPERTIES/FILE\n",
    "\n gatk forwards commands to GATK and adds some sugar for submitting spark jobs\n",
    "\n   --spark-runner <target>    controls how spark tools are run\n",
    "     valid targets are:\n",
    "     LOCAL:      run using the in-memory spark runner\n",
    "     SPARK:      run using spark-submit on an existing cluster \n",
    "                 --spark-master must be specified\n",
    "                 --spark-submit-command may be specified to control the Spark submit command\n",
    "                 arguments to spark-submit may optionally be specified after -- \n",
    "     GCS:        run using Google cloud dataproc\n",
    "                 commands after the -- will be passed to dataproc\n",
    "                 --cluster <your-cluster> must be specified after the --\n",
    "                 spark properties and some common spark-submit parameters will be translated \n",
    "                 to dataproc equivalents\n",
    "\n   --dry-run      may be specified to output the generated command line without running it\n",
    "   --java-options 'OPTION1[ OPTION2=Y ... ]'   optional - pass the given string of options to the \n",
    "                 java JVM at runtime.  \n",
    "                 Java options MUST be passed inside a single string with space-separated values.\n",
    "\n   --debug-port <number> sets up a Java VM debug agent to listen to debugger connections on a\n",
    "                         particular port number. This in turn will add the necessary java VM arguments\n",
    "                         so that you don't need to explicitly indicate these using --java-options.\n",
    "   --debug-suspend       sets the Java VM debug agent up so that the run get immediatelly suspended\n",
    "                         waiting for a debugger to connect. By default the port number is 5005 but\n",
    "                         can be customized using --debug-port\n",
);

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
    if args.len() == 1 && args[0] == "--list" {
        args[0] = "--help".into();
    }
    // The order matters when flags are repeated or a value itself looks like a flag.
    let dryRun = takeFlag(args, "--dry-run");
    let debugPort = takeValueForArgument(args, "--debug-port")?;
    let debugSuspend = takeFlag(args, "--debug-suspend");
    let javaOptions = takeValueForArgument(args, "--java-options")?;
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
        return Err("Spark is unavailable with the jvm-free backend".into());
    }
    if javaOptions.is_some() || debugPort.is_some() || debugSuspend {
        return Err("JVM options are unavailable with the jvm-free backend".into());
    }
    Ok(dryRun)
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
    if matches!(target.file_stem().and_then(OsStr::to_str), Some("java" | "javaw")) {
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
    let program = env::var_os("RUGATK_BIN").map(PathBuf::from)
        .unwrap_or_else(|| launcher.with_file_name(format!("gatk-rs{}", env::consts::EXE_SUFFIX)));
    runCommand(&launcher, &program, &args, dryRun).map_err(|e| {
        let cause = if let Some(n) = e.raw_os_error() {
            let text = e.to_string();
            let msg = text.strip_suffix(&format!(" (os error {n})")).unwrap_or(&text);
            format!("[Errno {n}] {msg}: '{}'", program.display())
        } else {
            e.to_string()
        };
        format!("Could not start the JVM-free RuGATK executable: {cause}")
    })
}

fn main() -> ExitCode {
    if env::var_os("RUGATK_BACKEND").is_some_and(|v| v != "jvm-free") {
        eprintln!("This standalone gatk launcher requires RUGATK_BACKEND=jvm-free or no backend override");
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
