//! upstream: src/main/java/org/broadinstitute/hellbender/utils/LoggingUtils.java @ 0cde69e
//! status: partial
//! omitted: levelFromLog4jLevel (no caller yet)
//!
//! The level mappings are GATK's; applying them to htsjdk, log4j, java.util.logging and
//! minlog is one JVM-global effect, issued in stock order.

use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown};
use crate::rugatk::spi::runtime::{Level, LogLevels, RuntimeService};

pub const CLASS_NAME: &str = "org.broadinstitute.hellbender.utils.LoggingUtils";

/// `levelToLog4jLevel(Log.LogLevel picardLevel)` (`None` where the BiMap has no entry).
pub fn levelToLog4jLevel(picardLevel: &str) -> Option<Level> {
    match picardLevel {
        "ERROR" => Some(Level::Error),
        "WARNING" => Some(Level::Warn),
        "INFO" => Some(Level::Info),
        "DEBUG" => Some(Level::Debug),
        _ => None,
    }
}

fn log4j_name(picardLevel: &str) -> Option<&'static str> {
    Some(match picardLevel {
        "ERROR" => "ERROR",
        "WARNING" => "WARN",
        "INFO" => "INFO",
        "DEBUG" => "DEBUG",
        _ => return None,
    })
}

/// `levelToJavaUtilLevel(Log.LogLevel picardLevel)`.
fn levelToJavaUtilLevel(picardLevel: &str) -> Option<&'static str> {
    Some(match picardLevel {
        "ERROR" => "SEVERE",
        "WARNING" => "WARNING",
        "INFO" => "INFO",
        "DEBUG" => "FINEST",
        _ => return None,
    })
}

/// The `setMinLogLoggingLevel` switch.
fn minlog(picardLevel: &str) -> Option<&'static str> {
    Some(match picardLevel {
        "DEBUG" => "DEBUG",
        "INFO" => "INFO",
        "WARNING" => "WARN",
        "ERROR" => "ERROR",
        _ => return None,
    })
}

/// `setLoggingLevel(Log.LogLevel verbosity)`: htsjdk, then log4j (the `LoggerConfig` that
/// governs this class's logger name), then java.util.logging's console handler, then minlog.
pub fn setLoggingLevel(s: &mut Session, verbosity: &str) -> JResult<()> {
    let (Some(log4j), Some(jul), Some(minlog)) = (
        log4j_name(verbosity),
        levelToJavaUtilLevel(verbosity),
        minlog(verbosity),
    ) else {
        return Err(Thrown::bug(format!("Log.LogLevel {verbosity} has no mapping")));
    };
    s.set_log_levels(&LogLevels {
        htsjdk: verbosity.to_owned(),
        log4j: log4j.to_owned(),
        jul: jul.to_owned(),
        minlog: minlog.to_owned(),
        logger_config: CLASS_NAME.to_owned(),
    })
}
