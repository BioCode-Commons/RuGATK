//! upstream: src/main/java/org/broadinstitute/hellbender/exceptions/UserException.java @ 0cde69e
//! status: partial
//! omitted: the nested subclasses other than BadInput and BadTempDir (each arrives with the
//!   first ported command that throws it); getMessage(Throwable) (no caller yet)
//!
//! Exceptions are values ([`Thrown`]); a constructor returns the exception to raise.

use crate::java::lang::JStr::JStr;
use crate::org::broadinstitute::hellbender::cmdline::StandardArgumentDefinitions;
use crate::org::broadinstitute::hellbender::utils::io::IOUtils;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JClass, JResult, Thrown, jdk};
use crate::rugatk::boundary::wire::Handle;

pub const CLASS_NAME: &str = "org.broadinstitute.hellbender.exceptions.UserException";

/// `org.broadinstitute.hellbender.exceptions.UserException extends RuntimeException`.
pub static CLASS: JClass = JClass {
    name: CLASS_NAME,
    supers: &[jdk::RUNTIME_EXCEPTION, jdk::EXCEPTION, jdk::THROWABLE],
};

/// `UserException(String msg)`.
pub fn new(msg: impl Into<JStr>) -> Thrown {
    Thrown::new(&CLASS, msg)
}

/// `UserException(String message, Throwable throwable)`.
pub fn new_with_cause(message: Option<JStr>, cause: Thrown) -> Thrown {
    Thrown::with_cause(&CLASS, message, Some(cause))
}

/// `String.format` with `%s` conversions only, each argument already a Java string or null.
fn format_s(format: &str, args: &[Option<&JStr>]) -> JStr {
    let mut out = JStr::new();
    let mut args = args.iter();
    let mut rest = format;
    while let Some(at) = rest.find("%s") {
        out.push_str(&rest[..at]);
        match args.next() {
            Some(Some(a)) => out.push_jstr(a),
            _ => out.push_str("null"),
        }
        rest = &rest[at + 2..];
    }
    out.push_str(rest);
    out
}

/// `UserException.BadInput`.
pub mod BadInput {
    use super::*;

    pub static CLASS: JClass = JClass {
        name: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        supers: &[
            super::CLASS_NAME,
            jdk::RUNTIME_EXCEPTION,
            jdk::EXCEPTION,
            jdk::THROWABLE,
        ],
    };

    /// `BadInput(String message)`.
    pub fn new(message: &JStr) -> Thrown {
        Thrown::new(&CLASS, format_s("Bad input: %s", &[Some(message)]))
    }
}

/// `UserException.BadTempDir`.
pub mod BadTempDir {
    use super::*;

    pub static CLASS: JClass = JClass {
        name: "org.broadinstitute.hellbender.exceptions.UserException$BadTempDir",
        supers: &[
            super::CLASS_NAME,
            jdk::RUNTIME_EXCEPTION,
            jdk::EXCEPTION,
            jdk::THROWABLE,
        ],
    };

    fn message_format() -> String {
        format!(
            "Failure working with the tmp directory %s. Try changing the tmp dir with with --{} on the command line.  Exact error was %s",
            StandardArgumentDefinitions::TMP_DIR_NAME
        )
    }

    /// `BadTempDir(Path tmpDir, String message, Throwable cause)`.
    pub fn new_path(
        s: &mut Session,
        tmp_dir: Handle,
        message: Option<&JStr>,
        cause: Thrown,
    ) -> JResult<Thrown> {
        let dir = IOUtils::getAbsolutePathWithoutFileProtocol(s, tmp_dir)?;
        Ok(Thrown::with_cause(
            &CLASS,
            Some(format_s(&message_format(), &[Some(&dir), message])),
            Some(cause),
        ))
    }
}
