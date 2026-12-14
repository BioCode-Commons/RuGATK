//! Replay of recorded boundary traffic (S0a), for tests without a JVM.
//!
//! The implementation lives in rugatk-core (`rugatk::boundary::replay`), because tests of
//! ported logic run in rugatk-core, which must not depend on JNI. Record a real run with
//! `RUGATK_RECORD=<file>`; replay it with `ReplayChannel::open(<file>)` and
//! `rugatk::launch::run`. Every request is checked byte for byte against the recording.

pub use rugatk_core::rugatk::boundary::replay::*;
