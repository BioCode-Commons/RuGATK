//! ReadNameReadFilter.test. Read names are matched exactly.
use super::{bad_record, rf, HtsResult, SAMRecord, Spec};
use std::collections::HashSet;

pub(super) const ARGUMENT: (Spec<'static>, &str) = (
    Spec::new(rf::READ_NAME_LONG_NAME, "", false, true),
    "ReadNameReadFilter",
);

#[inline]
pub(super) fn test(read: &SAMRecord, read_names: &HashSet<&str>) -> HtsResult<bool> {
    Ok(read
        .tryGetReadName()
        .map_err(bad_record)?
        .is_some_and(|name| read_names.contains(name)))
}
