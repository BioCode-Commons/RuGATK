//! SampleReadFilter.test resolves the sample through the read group.
use super::{read_group_record, rf, HtsResult, SAMRecord, Spec};
use std::collections::HashSet;

pub(super) const ARGUMENT: (Spec<'static>, &str) = (
    Spec::new(rf::SAMPLE_NAME, rf::SAMPLE_NAME, false, true),
    "SampleReadFilter",
);

#[inline]
pub(super) fn test(read: &SAMRecord, inverted: bool, samples: &HashSet<&str>) -> HtsResult<bool> {
    let sample = read_group_record(read, inverted)?.and_then(|rg| rg.getSample());
    Ok(sample.is_some_and(|name| samples.contains(name)))
}
