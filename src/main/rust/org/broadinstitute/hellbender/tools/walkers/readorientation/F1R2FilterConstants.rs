//! Trinucleotide context and state dimensions.
use crate::artifact_state::ArtifactState;
pub const REF_CONTEXT_PADDING: i32 = 1;
pub const MIDDLE_INDEX: usize = REF_CONTEXT_PADDING as usize;
pub const REFERENCE_CONTEXT_SIZE: usize = MIDDLE_INDEX * 2 + 1;
pub const NUM_STATES: usize = ArtifactState::getStates().len();
pub const NUM_KMERS: usize = 4usize.pow(REFERENCE_CONTEXT_SIZE as u32);

pub const DEFAULT_MAX_DEPTH: i32 = 200;
pub const FIELD_SEPARATOR: &str = "_";
pub const BIN_NAME: &str = "depth";
