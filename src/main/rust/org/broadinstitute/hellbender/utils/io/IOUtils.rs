//! upstream: src/main/java/org/broadinstitute/hellbender/utils/io/IOUtils.java @ 0cde69e
//! status: partial
//! omitted: every method except getAbsolutePathWithoutFileProtocol (file and stream helpers
//!   arrive with B5, the reference and byte-stream service)

use crate::java::lang::JStr::JStr;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown};
use crate::rugatk::boundary::wire::Handle;
use crate::rugatk::spi::runtime::{Invocation, RValue, RuntimeService};

/// `getAbsolutePathWithoutFileProtocol(Path path)`:
/// `path.toAbsolutePath().toUri().toString().replaceFirst("^file://", "")`.
pub fn getAbsolutePathWithoutFileProtocol(s: &mut Session, path: Handle) -> JResult<JStr> {
    let results = s.invoke(&[
        Invocation::call_on(path, "java.nio.file.Path", "toAbsolutePath", &[], vec![]),
        Invocation::call_on_result(0, "java.nio.file.Path", "toUri", &[], vec![]),
        Invocation::call_on_result(1, "java.net.URI", "toString", &[], vec![]),
    ])?;
    let mut last = None;
    for r in results {
        last = Some(r?);
    }
    let uri = match last {
        Some(RValue::Str(u)) => u,
        other => return Err(Thrown::bug(format!("URI.toString returned {other:?}"))),
    };
    // The regex `^file://` matches only the literal prefix.
    let prefix = JStr::from("file://");
    Ok(if uri.startsWith(&prefix) {
        JStr::from_slice(&uri.as_units()[prefix.as_units().len()..])
    } else {
        uri
    })
}

