//! The one call of the boundary, abstracted over how it reaches the JVM.
//!
//! `long call(int service, int op, long handle, ByteBuffer req, ByteBuffer resp)` is the
//! only method Rust invokes in Java. Implementations:
//! - the JNI channel in crates/boundary-jni (production; direct buffers over Rust memory);
//! - [`super::replay::ReplayChannel`], which answers from a recording, with no JVM;
//! - [`super::replay::RecordingChannel`], which records any channel's traffic;
//! - a pipe channel in the test kit, which drives a JVM subprocess with the same Java code.
//!
//! Return value of the Java method: the status in bits 48..55 and a length in bits 0..47.
//! - [`Status::Ok`]: the response holds `length` bytes (one message).
//! - [`Status::Exception`]: the response holds an exception token table (row 0 thrown).
//! - [`Status::TooSmall`]: the response did not fit; `length` is the size needed. Java has
//!   kept the finished response, so the channel grows its buffer and calls service 0, op
//!   [`RESUME`], which returns it. The operation is never executed twice. Channels handle
//!   this themselves and never return `TooSmall`.
//! - [`Status::Protocol`]: Java rejected the request itself (unknown service or op,
//!   malformed message); the response holds a token describing the failure. Always a bug.

use std::fmt;

/// Bit position of the status in the `long` result.
pub const STATUS_SHIFT: u32 = 48;
/// Mask of the length in the `long` result.
pub const LENGTH_MASK: i64 = (1 << STATUS_SHIFT) - 1;
/// Service 0, op 0: return the response kept after a [`Status::TooSmall`].
pub const RESUME: u32 = 0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Status {
    Ok = 0,
    Exception = 1,
    TooSmall = 2,
    Protocol = 3,
}

impl Status {
    /// Splits the `long` returned by `Boundary.call`.
    pub fn decode(r: i64) -> Result<(Status, usize), ChannelError> {
        let status = match (r >> STATUS_SHIFT) & 0xff {
            0 => Status::Ok,
            1 => Status::Exception,
            2 => Status::TooSmall,
            3 => Status::Protocol,
            s => return Err(ChannelError(format!("unknown call status {s} in {r:#x}"))),
        };
        if r < 0 {
            return Err(ChannelError(format!("negative call result {r:#x}")));
        }
        Ok((status, (r & LENGTH_MASK) as usize))
    }

    pub fn encode(self, len: usize) -> i64 {
        ((self as i64) << STATUS_SHIFT) | (len as i64 & LENGTH_MASK)
    }
}

/// The channel itself failed (JNI error, broken pipe, replay mismatch). Always a bug.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChannelError(pub String);

impl fmt::Display for ChannelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "boundary channel failed: {}", self.0)
    }
}

impl std::error::Error for ChannelError {}

/// Transport counters, reported in the provenance record.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TransportStats {
    /// Invocations of the Java `call` method, RESUME calls included (JNI calls for the JNI channel).
    pub transport_calls: u64,
    /// RESUME calls after a TooSmall status.
    pub resumes: u64,
    pub request_bytes: u64,
    pub response_bytes: u64,
    /// Wall time spent inside the Java method, in nanoseconds.
    pub nanos: u64,
}

/// A way to invoke `Boundary.call`.
pub trait Channel {
    /// The request buffer. The caller clears it, writes one message and calls [`Channel::send`].
    fn request(&mut self) -> &mut Vec<u8>;

    /// Sends the request buffer and returns the final status (never `TooSmall`) and the
    /// response bytes, which stay valid until the next call.
    fn send(&mut self, service: u32, op: u32, handle: i64) -> Result<(Status, &[u8]), ChannelError>;

    /// Short description for diagnostics and provenance (`jni`, `pipe`, `replay`, ...).
    fn describe(&self) -> String;

    fn stats(&self) -> TransportStats;
}
