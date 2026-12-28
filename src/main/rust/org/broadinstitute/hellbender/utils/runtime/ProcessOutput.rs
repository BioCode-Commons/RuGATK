#![allow(non_snake_case)]
use crate::{
    captured_stream_output::CapturedStreamOutput,
    captured_stream_output_snapshot::CapturedStreamOutputSnapshot,
    failure::{Failure, HtsResult},
    stream_output::StreamOutput,
};

pub struct ProcessOutput<S = CapturedStreamOutput> {
    exitValue: i32,
    stdout: S,
    stderr: S,
}
impl<S> ProcessOutput<S> {
    pub fn new(exitValue: i32, stdout: S, stderr: S) -> Self {
        Self {
            exitValue,
            stdout,
            stderr,
        }
    }
    pub fn getExitValue(&self) -> i32 {
        self.exitValue
    }
    pub fn getStdout(&self) -> &S {
        &self.stdout
    }
    pub fn getStderr(&self) -> &S {
        &self.stderr
    }
}

fn statusSummary<S: StreamOutput>(exitValue: i32, streams: Option<(&S, &S)>) -> String {
    let mut message = String::new();
    if exitValue == 137 {
        message.push_str("\nThe exit code indicates that the process was terminated. This may mean the process requires additional memory.\n");
    }
    if let Some((stdout, stderr)) = streams {
        message.push_str(&format!(
            "\nStdout: {}\nStderr: {}",
            stdout.getBufferString(),
            stderr.getBufferString()
        ));
    }
    message
}

impl ProcessOutput {
    pub fn getStatusSummary(&self, includeStdout: bool) -> String {
        statusSummary(self.exitValue, includeStdout.then_some((&self.stdout, &self.stderr)))
    }
}

impl ProcessOutput<Option<CapturedStreamOutputSnapshot>> {
    /// A pending listener yields null, whereas a completed empty buffer is a
    /// valid stream. Java dereferences stdout before stderr, only on request.
    pub fn getStatusSummary(&self, includeStdout: bool) -> HtsResult<String> {
        let streams = if includeStdout {
            let missing = |getter: &str| {
                Failure(3, format!(
                    "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.runtime.StreamOutput.getBufferString()\" because the return value of \"org.broadinstitute.hellbender.utils.runtime.ProcessOutput.{getter}()\" is null"
                ))
            };
            let stdout = self.stdout.as_ref().ok_or_else(|| missing("getStdout"))?;
            let stderr = self.stderr.as_ref().ok_or_else(|| missing("getStderr"))?;
            Some((stdout, stderr))
        } else {
            None
        };
        Ok(statusSummary(self.exitValue, streams))
    }
}
