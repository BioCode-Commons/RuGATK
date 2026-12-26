//! Scope the log threshold to a native command on the calling thread.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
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

pub(crate) fn withVerbosity<T>(
    value: Option<&str>,
    run: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<T> {
    let level = match value.unwrap_or("INFO") {
        "ERROR" => LogLevel::Error,
        "WARNING" => LogLevel::Warning,
        "INFO" => LogLevel::Info,
        "DEBUG" => LogLevel::Debug,
        v => return Err(Failure(1, format!("Argument verbosity has a bad value: {v}. '{v}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))),
    };
    struct Restore(LogLevel);
    impl Drop for Restore {
        fn drop(&mut self) {
            VERBOSITY.set(self.0);
        }
    }
    let _restore = Restore(VERBOSITY.replace(level));
    run()
}
pub(crate) fn infoEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Info
}
pub(crate) fn warnEnabled() -> bool {
    VERBOSITY.get() >= LogLevel::Warning
}
