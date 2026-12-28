//! Child process lifetime and shared stdout/stderr routing.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    process_settings::ProcessSettings,
};
use std::{
    io::{self, Read},
    process::{Child, Command, Stdio},
    sync::{
        atomic::{AtomicU64, Ordering},
        Mutex,
    },
};
static NEXT_ID: AtomicU64 = AtomicU64::new(0);
static RUNNING: Mutex<Vec<u64>> = Mutex::new(Vec::new());

pub struct ProcessControllerBase {
    controllerId: u64,
    destroyed: bool,
}
/// Keep the pipe type through capture. Streaming readers need the file
/// descriptor to check for immediately available data after a blocking read.
pub(crate) enum ProcessPipe {
    Shared(io::PipeReader),
    Stdout(std::process::ChildStdout),
    Stderr(std::process::ChildStderr),
    Empty,
}

impl Read for ProcessPipe {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Shared(pipe) => pipe.read(bytes),
            Self::Stdout(pipe) => pipe.read(bytes),
            Self::Stderr(pipe) => pipe.read(bytes),
            Self::Empty => Ok(0),
        }
    }
}

pub(crate) struct Running {
    pub child: Child,
    pub stdout: Option<ProcessPipe>,
    pub stderr: Option<ProcessPipe>,
    controllerId: u64,
}
impl Drop for Running {
    fn drop(&mut self) {
        // A failed pipe setup or a bad input must not leave a child waiting for stdin.
        self.child.stdin.take();
        if !matches!(self.child.try_wait(), Ok(Some(_))) {
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
        RUNNING
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .retain(|id| *id != self.controllerId);
    }
}
pub(crate) fn gatk(message: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}
pub(crate) fn ioReason(e: &io::Error) -> String {
    let reason = e.to_string();
    reason
        .split(" (os error ")
        .next()
        .unwrap_or(&reason)
        .to_owned()
}
pub(crate) fn badInput(path: &std::path::Path, error: &io::Error) -> Failure {
    Failure(
        2,
        format!(
            "org.broadinstitute.hellbender.exceptions.UserException$BadInput: Bad input: {} ({})",
            path.display(),
            ioReason(error)
        ),
    )
}
impl Default for ProcessControllerBase {
    fn default() -> Self {
        Self::new()
    }
}
impl ProcessControllerBase {
    pub fn new() -> Self {
        Self {
            controllerId: NEXT_ID.fetch_add(1, Ordering::Relaxed),
            destroyed: false,
        }
    }
    pub fn getRunning() -> Vec<u64> {
        RUNNING.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }
    pub fn tryCleanShutdown(&mut self) {
        self.destroyed = true;
    }
    pub(crate) fn launchProcess(&self, settings: &ProcessSettings<'_>) -> HtsResult<Running> {
        if self.destroyed {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: This controller was destroyed".into(),
            ));
        }
        let (name, args) = settings.getCommand().split_first().ok_or_else(|| {
            Failure(
                3,
                "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                    .into(),
            )
        })?;
        let mut cmd = Command::new(name);
        cmd.args(args);
        if let Some(dir) = settings.getDirectory() {
            cmd.current_dir(dir);
        }
        if let Some(env) = settings.getEnvironment() {
            cmd.env_clear().envs(env);
        }
        let launchError = |e: io::Error| {
            let dir = settings
                .getDirectory()
                .map(|p| format!(" (in directory \"{}\")", p.display()))
                .unwrap_or_default();
            let reason = if e.kind() == io::ErrorKind::InvalidInput {
                "invalid null character in command".to_string()
            } else {
                format!("error={}, {}", e.raw_os_error().unwrap_or(0), ioReason(&e))
            };
            gatk(format!(
                "Unable to start command: {}\nReason: Cannot run program \"{name}\"{dir}: {reason}",
                settings.getCommandString()
            ))
        };
        // Even empty stdin is a closed pipe in ProcessBuilder, not an inherited terminal.
        cmd.stdin(Stdio::piped());
        let shared = if settings.isRedirectErrorStream() {
            let (rx, tx) = io::pipe().map_err(launchError)?;
            cmd.stdout(tx.try_clone().map_err(launchError)?).stderr(tx);
            Some(rx)
        } else {
            cmd.stdout(Stdio::piped()).stderr(Stdio::piped());
            None
        };
        let mut child = cmd.spawn().map_err(launchError)?;
        drop(cmd);
        let stdout = match shared {
            Some(rx) => ProcessPipe::Shared(rx),
            None => ProcessPipe::Stdout(child.stdout.take().unwrap()),
        };
        let stderr = match child.stderr.take() {
            Some(rx) => ProcessPipe::Stderr(rx),
            None => ProcessPipe::Empty,
        };
        RUNNING
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(self.controllerId);
        Ok(Running {
            child,
            stdout: Some(stdout),
            stderr: Some(stderr),
            controllerId: self.controllerId,
        })
    }
}
