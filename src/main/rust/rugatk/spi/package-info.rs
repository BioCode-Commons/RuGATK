//! Service traits through which ported code reaches the pinned third-party Java code.
//!
//! One file per service family, for example `reads.rs` or `features.rs`. Each call covers a
//! batch, never a single field. crates/boundary-jni implements the traits over JNI, and a
//! replay implementation serves tests. See docs/BOUNDARY.md.
