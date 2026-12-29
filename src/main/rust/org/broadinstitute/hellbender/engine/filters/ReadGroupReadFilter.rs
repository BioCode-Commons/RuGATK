//! ReadGroupReadFilter.test compares the RG identifier on the record.
use super::{bad_record, read_group, rf, HtsResult, SAMRecord, Spec};

pub(super) const ARGUMENT: (Spec<'static>, &str) = (
    Spec::new(rf::KEEP_READ_GROUP_LONG_NAME, "", false, false),
    "ReadGroupReadFilter",
);

#[inline]
pub(super) fn test(read: &SAMRecord, group: Option<&str>) -> HtsResult<bool> {
    let rg = read_group(read)?;
    let Some(group) = group else { return Ok(false) };
    // With the default filter disabled a missing RG reaches rg.equals(...).
    let rg = rg.ok_or_else(|| bad_record(
        "java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"rg\" is null"
    ))?;
    Ok(rg == group)
}
