use crate::{reference_types::HtsResult, sam_record_read::ReadData};

pub(crate) fn test(read: &mut ReadData) -> HtsResult<bool> {
    // MarkDuplicatesSparkUtils.OPTICAL_DUPLICATE_TOTAL_ATTRIBUTE_NAME.
    use crate::java_stack_trace::{AtJavaSite, Site};
    Ok(read
        .getAttributeAsInteger("OD")
        .at_pending(read.env, Site::new(
            "org.broadinstitute.hellbender.engine.filters.NotOpticalDuplicateReadFilter",
            "test", "NotOpticalDuplicateReadFilter.java", 19,
        ))?
        .is_none_or(|value| value == 0))
}
