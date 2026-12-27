#![allow(non_snake_case)]
use crate::{captured_stream_output::CapturedStreamOutput, stream_output::StreamOutput};
pub struct ProcessOutput {
    exitValue: i32,
    stdout: CapturedStreamOutput,
    stderr: CapturedStreamOutput,
}
impl ProcessOutput {
    pub fn new(exitValue: i32, stdout: CapturedStreamOutput, stderr: CapturedStreamOutput) -> Self {
        Self {
            exitValue,
            stdout,
            stderr,
        }
    }
    pub fn getExitValue(&self) -> i32 {
        self.exitValue
    }
    pub fn getStdout(&self) -> &CapturedStreamOutput {
        &self.stdout
    }
    pub fn getStderr(&self) -> &CapturedStreamOutput {
        &self.stderr
    }
    pub fn getStatusSummary(&self, includeStdout: bool) -> String {
        let mut message = String::new();
        if self.exitValue == 137 {
            message.push_str("\nThe exit code indicates that the process was terminated. This may mean the process requires additional memory.\n");
        }
        if includeStdout {
            message.push_str(&format!(
                "\nStdout: {}\nStderr: {}",
                self.stdout.getBufferString(),
                self.stderr.getBufferString()
            ));
        }
        message
    }
}
