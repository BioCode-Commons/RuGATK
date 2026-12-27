//! Hidden checkpoint options shared with RampedHaplotypeCaller.
#![allow(non_camel_case_types, non_snake_case)]
use std::path::PathBuf;

pub const RAMPS_DEBUG_READS_LONG_NAME: &str = "ramps-debug-reads";
pub const RAMPS_DEBUG_POST_ASSEMBLER_ON_LONG_NAME: &str = "ramps-debug-post-assembler-on";
pub const OFF_RAMP_TYPE: &str = "off-ramp-type";
pub const OFF_RAMP_FILE: &str = "off-ramp-file";
pub const ON_RAMP_TYPE: &str = "on-ramp-type";
pub const ON_RAMP_FILE: &str = "on-ramp-file";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OffRampTypeEnum {
    NONE,
    PRE_FILTER_OFF,
    PRE_ASSEMBLER_OFF,
    POST_ASSEMBLER_OFF,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OnRampTypeEnum {
    NONE,
    POST_FILTER_ON,
    POST_ASSEMBLER_ON,
}

/// Absence of an enum is distinct from an explicitly supplied NONE.
#[derive(Clone, Debug, Default)]
pub struct RampedHaplotypeCallerArgumentCollection {
    pub offRampType: Option<OffRampTypeEnum>,
    pub offRampFile: Option<PathBuf>,
    pub onRampType: Option<OnRampTypeEnum>,
    pub onRampFile: Option<PathBuf>,
    pub rampsDebugReads: Option<String>,
    pub rampsDebugPostAssemblerOn: bool,
}
