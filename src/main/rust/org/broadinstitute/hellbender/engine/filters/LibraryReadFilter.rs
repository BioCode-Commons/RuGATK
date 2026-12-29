//! LibraryReadFilter.test resolves the library through the read group.
use super::{read_group_record, rf, HtsResult, SAMRecord, Spec};
use std::collections::HashSet;

pub(super) const ARGUMENT: (Spec<'static>, &str) = (
    Spec::new(rf::LIBRARY_NAME, rf::LIBRARY_NAME, false, true),
    "LibraryReadFilter",
);

#[inline]
pub(super) fn test(read: &SAMRecord, inverted: bool, libraries: &HashSet<&str>) -> HtsResult<bool> {
    let library = read_group_record(read, inverted)?.and_then(|rg| rg.getLibrary());
    Ok(library.is_some_and(|name| libraries.contains(name)))
}
