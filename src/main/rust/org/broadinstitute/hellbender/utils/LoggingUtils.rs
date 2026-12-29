//! One thread-local threshold for the native command and its HTSJDK calls.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::util::{Log, LogLevel};

pub enum LoggingUtils {}

impl LoggingUtils {
    pub fn levelFromLog4jLevel(level: &str) -> Option<LogLevel> {
        match level {
            "ERROR" => Some(LogLevel::ERROR),
            "WARN" => Some(LogLevel::WARNING),
            "INFO" => Some(LogLevel::INFO),
            "DEBUG" => Some(LogLevel::DEBUG),
            _ => None,
        }
    }

    pub const fn levelToLog4jLevel(level: LogLevel) -> &'static str {
        match level {
            LogLevel::WARNING => "WARN",
            other => other.name(),
        }
    }

    pub const fn levelToJavaUtilLevel(level: LogLevel) -> &'static str {
        match level {
            LogLevel::ERROR => "SEVERE",
            LogLevel::DEBUG => "FINEST",
            other => other.name(),
        }
    }

    /// The native logger restores the previous level on return and unwind.
    /// Nested commands and parallel callers never change the process default.
    pub fn setLoggingLevel<T>(verbosity: LogLevel, run: impl FnOnce() -> T) -> T {
        Log::withLogLevel(verbosity, run)
    }

    /// Barclay validates command lines before applying the tool's verbosity.
    pub(crate) fn logDuringParsing(level: LogLevel, source: &str, message: std::fmt::Arguments<'_>) {
        use std::{io::Write, time::{SystemTime, UNIX_EPOCH}};
        let now = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default();
        let seconds = now.as_secs() as i64;
        let offset = rupicard_jdk::java::util::date::local_offset_seconds(seconds);
        let local = (seconds + i64::from(offset)).rem_euclid(86_400);
        let _ = writeln!(
            std::io::stderr().lock(),
            "{:02}:{:02}:{:02}.{:03} {:<5} {source} - {message}",
            local / 3600, local / 60 % 60, local % 60, now.subsec_millis(),
            Self::levelToLog4jLevel(level),
        );
    }
}

pub(crate) fn parseVerbosity(value: &str) -> HtsResult<LogLevel> {
    LogLevel::valueOf(value).map_err(|_| Failure(1, format!(
        "Argument verbosity has a bad value: {value}. '{value}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "
    )))
}

/// A cleared enum is distinct from an omitted option. It can be bound,
/// but CommandLineProgram cannot apply it when starting the tool.
pub(crate) fn bindVerbosity(value: Option<&str>) -> HtsResult<Option<LogLevel>> {
    match value {
        Some("null") => Ok(None),
        value => parseVerbosity(value.unwrap_or("INFO")).map(Some),
    }
}

pub(crate) fn withBoundVerbosity<T>(
    level: Option<LogLevel>,
    run: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<T> {
    let level = level.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    LoggingUtils::setLoggingLevel(level, run)
}

pub(crate) fn withVerbosity<T>(
    value: Option<&str>,
    run: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<T> {
    let level = parseVerbosity(value.unwrap_or("INFO"))?;
    LoggingUtils::setLoggingLevel(level, run)
}

pub(crate) fn debugEnabled() -> bool {
    Log::isEnabled(LogLevel::DEBUG)
}

pub(crate) fn infoEnabled() -> bool {
    Log::isEnabled(LogLevel::INFO)
}

pub(crate) fn warnEnabled() -> bool {
    Log::isEnabled(LogLevel::WARNING)
}
