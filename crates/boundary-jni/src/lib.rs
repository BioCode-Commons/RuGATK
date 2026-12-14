//! JNI implementation of the rugatk-core service traits.
//!
//! This crate's cdylib is the native library that Boot.java loads (the `rugatk.core` system
//! property names it); it links rugatk-core statically. All JNI code in RuGATK lives here.
//!
//! - [`transport`]: the single JNI entry point and buffer protocol (S0a; lead-owned file).
//! - [`svc`]: one file per service family, `src/svc/<family>.rs`, implementing the trait in
//!   rugatk-core's `rugatk/spi/<family>.rs`. build.rs lists the files, so adding a family
//!   needs no edit here.
//! - [`replay`]: an implementation that replays recorded responses, for tests without a JVM.
//!
//! Skeleton: there is no transport logic yet. See docs/BOUNDARY.md.

// Until S0a uses them, mark the two dependencies as used.
use jni as _;
use rugatk_core as _;

pub mod replay;
pub mod transport;

/// Service family implementations, one module per file in src/svc.
pub mod svc {
    include!(concat!(env!("OUT_DIR"), "/svc_modules.rs"));
}
