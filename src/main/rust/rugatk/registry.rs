//! Native commands compiled into rugatk-core.
//!
//! build.rs fills [`TOOLS`] from the `crate::register_tool!` lines in port files and marks
//! a command verified when `routing/<Tool>.toml` says `status = "verified"`.

/// Makes the port of a command: the overrides of `CommandLineProgram` for its class. The
/// launcher (`rugatk::launch`) runs it through the ported `Main` and `CommandLineProgram`
/// template methods with the run's [`crate::rugatk::boundary::session::Session`].
pub type ToolMain = fn() -> Box<
    dyn crate::org::broadinstitute::hellbender::cmdline::CommandLineProgram::CommandLineProgram,
>;

/// One registered native command.
#[derive(Clone, Copy, Debug)]
pub struct Tool {
    /// Command name: the upstream class's simple name and the port file's stem.
    pub name: &'static str,
    /// Fully qualified upstream class, derived from the mirrored path.
    pub class: &'static str,
    /// Whether `routing/<name>.toml` marks the command verified.
    pub verified: bool,
    /// The command's entry point.
    pub main: ToolMain,
}

include!(concat!(env!("OUT_DIR"), "/rugatk_tools.rs"));

/// Returns the registered command with this name.
pub fn find(name: &str) -> Option<&'static Tool> {
    TOOLS
        .binary_search_by(|tool| tool.name.cmp(name))
        .ok()
        .map(|index| &TOOLS[index])
}
