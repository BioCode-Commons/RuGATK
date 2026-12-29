//! ReadGroupHasFlowOrderReadFilter tests presence, not the contents of FO.

static READ_GROUP_FILTERED: crate::one_shot_logger::OneShotLogger =
    crate::one_shot_logger::OneShotLogger::new("ReadGroupHasFlowOrderReadFilter");

pub(crate) fn test_native(
    group: Option<&ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord>,
    warn: bool,
) -> bool {
    let result = group.and_then(|rg| rg.getFlowOrder()).is_some();
    if !result {
        READ_GROUP_FILTERED.warn(warn, "at least one of  readgroup is missing or missing a flow order.");
    }
    result
}
