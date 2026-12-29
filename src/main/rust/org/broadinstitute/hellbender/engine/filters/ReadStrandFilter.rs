//! ReadStrandFilter.test checks the strand flag against the selected value.
use super::{rf, SAMRecord, Spec};

pub(super) const ARGUMENT: (Spec<'static>, &str) = (
    Spec::new(rf::KEEP_REVERSE_STRAND_ONLY_NAME, "", true, false),
    "ReadStrandFilter",
);

#[inline]
pub(super) fn test(read: &SAMRecord, keep_only_reverse: bool) -> bool {
    read.getReadNegativeStrandFlag() == keep_only_reverse
}
