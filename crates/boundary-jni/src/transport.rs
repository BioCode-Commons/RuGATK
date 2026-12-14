//! The JNI transport (S0a).
//!
//! One static method, `long call(int service, int op, long handle, ByteBuffer req,
//! ByteBuffer resp)`, with direct little-endian buffers owned by Rust. Each call returns one
//! status: OK, an exception token, or "response buffer too small" with the size needed.
//! The single entry point that Boot.main calls also lives here and turns a panic into the
//! internal-error exit. Shared file: edited by the lead only.
