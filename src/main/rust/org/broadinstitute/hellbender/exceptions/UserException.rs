//! User-facing errors use status 2. The CLI normally prints only the message.
//! Keep a fully qualified diagnostic for consumers that already report causes.
#![allow(non_snake_case)]

use crate::failure::{DetailedFailure, Failure};
use std::fmt::Display;

pub const CLASS: &str = "org.broadinstitute.hellbender.exceptions.UserException";
pub const COULD_NOT_CREATE_OUTPUT_FILE: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotCreateOutputFile";
pub const BAD_INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadInput";
pub const CANNOT_EXECUTE_SCRIPT: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$CannotExecuteScript";

pub enum UserException {}

impl UserException {
    pub fn new(message: impl Into<String>) -> Failure {
        Failure(2, message.into())
    }

    pub fn with_cause(message: String, cause: &str) -> Failure {
        let detail = format!("{CLASS}: {message}\nCaused by: {cause}");
        DetailedFailure(2, message, Some(detail))
    }

    pub fn getMessage<'a>(message: Option<&'a str>, class: &'a str) -> &'a str {
        message.unwrap_or(class)
    }

    // The String + Exception overload differs from the path + message overload.
    pub fn CouldNotReadInputFile(message: impl Display, cause: impl Display) -> Failure {
        Self::new(format!("Couldn't read file. Error was: {message} with exception: {cause}"))
    }

    pub fn could_not_read_path(path: impl Display, message: impl Display) -> Failure {
        Self::new(format!("Couldn't read file {path}. Error was: {message}"))
    }

    pub fn CouldNotCreateOutputFile(file: impl Display, reason: impl Display) -> Failure {
        Self::new(format!("Couldn't write file {file} because {reason}"))
    }

    // BucketUtils uses the constructor that takes a complete message and an
    // exception. Its message omits the "Couldn't write file" prefix.
    pub fn could_not_create_at(path: impl Display, cause: impl Display) -> Failure {
        Self::new(format!("Could not create file at path:{path} due to {cause}"))
    }

    pub fn BadTempDir(absolute_path: impl Display, reason: impl Display) -> Failure {
        Self::new(format!(
            "Failure working with the tmp directory {absolute_path}. Try changing the tmp dir with with --tmp-dir on the command line.  Exact error was {reason}"
        ))
    }

    pub fn BadInput(message: impl Display) -> Failure {
        Self::new(format!("Bad input: {message}"))
    }

    // ScriptExecutor reports the fully qualified exception as the primary text.
    pub fn CannotExecuteScript(executor: &str, message: impl Display) -> Failure {
        Self::new(format!("{CANNOT_EXECUTE_SCRIPT}: Unable to execute {executor} command: {message}"))
    }
}
