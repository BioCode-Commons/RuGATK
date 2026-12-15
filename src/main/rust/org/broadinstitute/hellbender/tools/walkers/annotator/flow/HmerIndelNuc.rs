//! Inherits HmerIndelLength.annotate and keeps the nucleotide field.
use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_HMER_INDEL_NUC]
}
