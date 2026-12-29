//! A caller-supplied command, working directory, and optional log capture.
//! No shell, preset tool, or implicit runtime selection.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    process_controller_base::ioReason,
};
use std::{
    collections::hash_map::RandomState,
    fmt,
    fs::{self, File, OpenOptions},
    hash::{BuildHasher, Hasher},
    io::{self, Read, Seek},
    path::{Path, PathBuf},
    process::{Child, Command, ExitStatus, Stdio},
    sync::atomic::{AtomicBool, Ordering},
    thread,
    time::Duration,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReturnStatus {
    SUCCESS,
    STARTFAIL,
    INTERRUPTION,
    STDIOFAIL,
    PGFAIL,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RuntimeInfo {
    pub returnStatus: ReturnStatus,
    pub stdoutMsg: Option<String>,
    pub stderrMsg: Option<String>,
    pub moduleName: String,
}

impl RuntimeInfo {
    pub fn new(
        moduleName: String,
        status: ReturnStatus,
        stdoutMsg: Option<String>,
        stderrMsg: Option<String>,
    ) -> Self {
        Self {
            returnStatus: status,
            stdoutMsg,
            stderrMsg,
            moduleName,
        }
    }

    pub fn toString(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for RuntimeInfo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let status = match self.returnStatus {
            ReturnStatus::STARTFAIL => " failed to start.",
            ReturnStatus::INTERRUPTION => " was interrupted.",
            ReturnStatus::STDIOFAIL => " stdout and stderr wasn't successfully captured.",
            ReturnStatus::PGFAIL => " returned with non-zero exit status, see stderr message for detailed return status.",
            ReturnStatus::SUCCESS => " successfully executed.",
        };
        writeln!(f, "{}\t{status}", self.moduleName)?;
        writeln!(f, " Module stdout message: ")?;
        writeln!(f, "{}", self.stdoutMsg.as_deref().unwrap_or("is empty"))?;
        writeln!(f, " Module stderr message: ")?;
        writeln!(f, "{}", self.stderrMsg.as_deref().unwrap_or("is empty"))
    }
}

// Files.createTempFile uses owner-only permissions and no delete-on-exit
// hook. Keep the original handle when redirecting and collecting the logs.
fn temporaryLog(prefix: &str) -> Result<(PathBuf, File), String> {
    let dir = std::env::temp_dir();
    let mut options = OpenOptions::new();
    options.read(true).write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    loop {
        let id = RandomState::new().build_hasher().finish();
        let path = dir.join(format!("{prefix}{id}log"));
        match options.open(&path) {
            Ok(file) => return Ok((path, file)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                let (kind, message) = match e.kind() {
                    io::ErrorKind::NotFound => ("NoSuchFileException", path.display().to_string()),
                    io::ErrorKind::PermissionDenied => {
                        ("AccessDeniedException", path.display().to_string())
                    }
                    _ => (
                        "FileSystemException",
                        format!("{}: {}", path.display(), ioReason(&e)),
                    ),
                };
                return Err(format!("{message}java.nio.file.{kind}: {message}\n"));
            }
        }
    }
}

fn readLog((path, mut file): (PathBuf, File)) -> io::Result<String> {
    // Never reopen a name under a shared temporary directory. A removed or
    // substituted path still reports a capture failure to the caller.
    let current = fs::symlink_metadata(&path)?;
    if !current.is_file() {
        return Err(io::Error::other("Captured output is no longer a regular file"));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let owned = file.metadata()?;
        if (current.dev(), current.ino()) != (owned.dev(), owned.ino()) {
            return Err(io::Error::other("Captured output was replaced"));
        }
    }
    file.rewind()?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    Ok(String::from_utf8(bytes)
        .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()))
}

fn startFailure(builder: &Command, error: io::Error) -> String {
    let name = builder.get_program().to_string_lossy();
    let directory = builder
        .get_current_dir()
        .map(|d| format!(" (in directory \"{}\")", d.display()))
        .unwrap_or_default();
    let reason = if error.kind() == io::ErrorKind::InvalidInput {
        "invalid null character in command".to_string()
    } else {
        format!(
            "error={}, {}",
            error.raw_os_error().unwrap_or(0),
            ioReason(&error)
        )
    };
    let message = format!("Cannot run program \"{name}\"{directory}: {reason}");
    // The returned diagnostic concatenates the exception message and
    // exception text. Native execution has no JVM frames to append.
    format!("{message}java.io.IOException: {message}\nCaused by: java.io.IOException: {reason}\n")
}

fn waitFor(mut child: Child, interrupt: Option<&AtomicBool>) -> io::Result<Option<ExitStatus>> {
    // ProcessBuilder leaves its stdin pipe open while waitFor is pending.
    let stdin = child.stdin.take();
    let Some(flag) = interrupt else {
        return child.wait().map(Some);
    };
    loop {
        if let Some(status) = child.try_wait()? {
            return Ok(Some(status));
        }
        if flag.swap(false, Ordering::AcqRel) {
            // InterruptedException returns control to the caller without
            // destroying the process. Reap it separately when it finishes.
            thread::Builder::new().spawn(move || {
                let _stdin = stdin;
                let _ = child.wait();
            })?;
            return Ok(None);
        }
        thread::sleep(Duration::from_millis(10));
    }
}

fn exitStatus(status: ExitStatus) -> i32 {
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        status
            .code()
            .unwrap_or_else(|| 128 + status.signal().unwrap_or(0))
    }
    #[cfg(not(unix))]
    {
        status.code().unwrap_or(1)
    }
}

pub trait ExternalCommandlineProgramModule {
    fn getModuleName(&self) -> String;
    fn initializeCommands(&self, pathToProgram: &Path) -> Vec<String>;
    fn setupWorkingEnvironment(&self, _builder: &mut Command, _args: &[String]) {}

    fn run(
        &self,
        pathToProgram: &Path,
        directoryToWorkIn: Option<&Path>,
        runtimeArguments: Option<&[String]>,
        enableSTDIOCapture: bool,
        workingEnvironmentArgs: &[String],
    ) -> HtsResult<RuntimeInfo> {
        self.runInterruptibly(
            pathToProgram,
            directoryToWorkIn,
            runtimeArguments,
            enableSTDIOCapture,
            workingEnvironmentArgs,
            None,
        )
    }

    /// A caller that needs Java Thread.interrupt semantics can supply a
    /// per-invocation flag. It is cleared when the wait consumes the signal.
    fn runInterruptibly(
        &self,
        pathToProgram: &Path,
        directoryToWorkIn: Option<&Path>,
        runtimeArguments: Option<&[String]>,
        enableSTDIOCapture: bool,
        workingEnvironmentArgs: &[String],
        interrupt: Option<&AtomicBool>,
    ) -> HtsResult<RuntimeInfo> {
        let commands = self.initializeCommands(pathToProgram);
        let mut arguments = commands.iter().chain(runtimeArguments.unwrap_or_default());
        let program = arguments.next().ok_or_else(|| {
            Failure(
                3,
                "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                    .into(),
            )
        })?;
        let mut builder = Command::new(program);
        // No capture means the caller receives empty strings. A pipe that
        // nobody drains would block waitFor once the child fills the buffer.
        builder
            .args(arguments)
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .stderr(Stdio::null());
        self.setupWorkingEnvironment(&mut builder, workingEnvironmentArgs);
        if let Some(dir) = directoryToWorkIn {
            builder.current_dir(dir);
        }
        let failure = |status, msg| RuntimeInfo::new(self.getModuleName(), status, None, Some(msg));
        let logs = if enableSTDIOCapture {
            // ProcessController normally drains pipes to memory. This module
            // redirects before launch and reads both files only after waitFor.
            let stdout = match temporaryLog("stdout") {
                Ok(log) => log,
                Err(msg) => return Ok(failure(ReturnStatus::STARTFAIL, msg)),
            };
            let stderr = match temporaryLog("stderr") {
                Ok(log) => log,
                Err(msg) => return Ok(failure(ReturnStatus::STARTFAIL, msg)),
            };
            let (out, err) = match stdout.1.try_clone().and_then(|out| {
                stderr.1.try_clone().map(|err| (out, err))
            }) {
                Ok(pair) => pair,
                Err(e) => return Ok(failure(ReturnStatus::STARTFAIL, ioReason(&e))),
            };
            builder.stdout(out).stderr(err);
            Some((stdout, stderr))
        } else {
            None
        };
        let child = match builder.spawn() {
            Ok(child) => child,
            Err(e) => return Ok(failure(ReturnStatus::STARTFAIL, startFailure(&builder, e))),
        };
        drop(builder);
        let Some(status) = waitFor(child, interrupt).map_err(|e| Failure(3, ioReason(&e)))? else {
            return Ok(failure(
                ReturnStatus::INTERRUPTION,
                "nulljava.lang.InterruptedException\n".into(),
            ));
        };
        let (out, err) = if let Some((stdout, stderr)) = logs {
            match readLog(stdout).and_then(|out| readLog(stderr).map(|err| (out, err))) {
                Ok(pair) => pair,
                Err(e) => return Ok(failure(ReturnStatus::STDIOFAIL, ioReason(&e))),
            }
        } else {
            (String::new(), String::new())
        };
        let code = exitStatus(status);
        if code != 0 {
            return Ok(failure(
                ReturnStatus::PGFAIL,
                format!(
                    "Program returned exit status {code}\n{}\n{out}\n{err}",
                    commands.iter().chain(runtimeArguments.unwrap_or_default())
                        .map(String::as_str).collect::<Vec<_>>().join(" "),
                ),
            ));
        }
        Ok(RuntimeInfo::new(
            self.getModuleName(),
            ReturnStatus::SUCCESS,
            Some(out),
            Some(err),
        ))
    }
}
