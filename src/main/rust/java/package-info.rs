//! Clean-room Rust versions of the JDK value semantics that GATK output depends on.
//!
//! Integer, character and string text, number parsing and `JStr` (J1); `HashMap` and
//! `HashSet` iteration order, `Random` and `Collections.shuffle` (J2). Paths mirror the JDK
//! packages, for example `java/util/HashMap.rs`. Written from the Javadoc and specifications
//! and verified by black-box tests against the reference JVM; never copied from OpenJDK.
