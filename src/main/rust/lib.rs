//! rugatk-core: Rust ports of GATK-owned logic.
//!
//! Third-party code (HTSJDK, Picard, Barclay, Commons Math, the JDK) stays in the pinned
//! Java and is reached only through the service traits in [`rugatk::spi`]. This crate never
//! depends on `jni`; crates/boundary-jni implements the traits.
//!
//! build.rs generates the module tree from the files under src/main/rust (and src/test/rust
//! when present) and the tool registry from `crate::register_tool!` lines. See docs/PORTING.md.

// Modules and functions keep their upstream Java names.
#![allow(non_snake_case)]

include!(concat!(env!("OUT_DIR"), "/rugatk_modules.rs"));

/// Registers the enclosing port file as the native implementation of a GATK command.
///
/// Write `crate::register_tool!(entry_fn);` at the start of a line in the port of the
/// command's class, for example `org/broadinstitute/hellbender/tools/DumpTabixIndex.rs`.
/// build.rs finds that line and lists the module in [`rugatk::registry::TOOLS`] under the
/// file stem, which is the command name. `entry_fn` is a [`rugatk::registry::ToolMain`]: it
/// returns the port's `CommandLineProgram` implementation.
#[macro_export]
macro_rules! register_tool {
    ($main:path) => {
        /// Entry point of this native command, listed in the tool registry by build.rs.
        pub const RUGATK_TOOL_MAIN: $crate::rugatk::registry::ToolMain = $main;
    };
}
