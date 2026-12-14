//! Ports of GATK-owned classes from `org.broadinstitute.hellbender`.
//!
//! Each upstream `src/main/java/.../Foo.java` has its port at the same path under
//! `src/main/rust` as `Foo.rs`, keeping the package path, class name and method names.
//! Port files start with the `//! upstream:`, `//! status:` and `//! omitted:` header
//! described in docs/PORTING.md.
