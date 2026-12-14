//! Constants shared by read inputs and GATKRead implementations.
//! The mutable default stringency lives in the JVM-visible static field of the same name.
pub const UNSET_POSITION: i32 = 0;
pub const UNSET_CONTIG: &str = "*";
pub const NO_MAPPING_QUALITY: i32 = 0;
pub const NULL_SEQUENCE_STRING: &str = "*";
pub const DEFAULT_READ_VALIDATION_STRINGENCY: &str = "DEFAULT_READ_VALIDATION_STRINGENCY";
pub const INITIAL_VALIDATION_STRINGENCY: &str = "SILENT";
pub const CLASS: &str = "org/broadinstitute/hellbender/utils/read/ReadConstants";
