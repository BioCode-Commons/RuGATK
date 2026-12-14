use crate::{reference_types::HtsResult, sam_record_read::ReadData};

pub(crate) fn test(read: &mut ReadData) -> HtsResult<bool> {
    // MarkDuplicatesSparkUtils.OPTICAL_DUPLICATE_TOTAL_ATTRIBUTE_NAME.
    Ok(read
        .getAttributeAsInteger("OD")?
        .is_none_or(|value| value == 0))
}
