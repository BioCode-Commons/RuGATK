//! Clean-room Rust implementations of the Java SE 17 value semantics needed by
//! GATK-owned Rust code (work package J1).
//!
//! Everything here is written from the Java SE 17 API specification (Javadoc)
//! and the Java Language Specification, and verified only by black-box
//! comparison with a Temurin 17 JVM. No OpenJDK source was consulted.
//!
//! The module tree mirrors `src/main/rust/java/lang/` in `rugatk-core`.

pub mod java;
