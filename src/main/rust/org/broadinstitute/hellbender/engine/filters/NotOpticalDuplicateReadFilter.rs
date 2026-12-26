#[cfg(feature = "htsjdk-jni")]
use crate::{reference_types::HtsResult, sam_record_read::ReadData};

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "jvm-free")]
pub(crate) fn test_native(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
) -> crate::failure::HtsResult<bool> {
    use crate::failure::Failure;
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;
    use rupicard_jdk::java::lang::{integer, j_str::JStr};
    // SAMRecordToGATKReadAdapter.getAttributeAsInteger reads OD, not the
    // duplicate flag. Java parses non-Integer scalar values through toString.
    let Some(value) = read.getAttribute("OD").map_err(|e| Failure(3, e.to_string()))? else {
        return Ok(true);
    };
    let count = match value {
        SAMTagValue::String(text) => integer::parseInt(&JStr::from(text.as_str())).ok(),
        SAMTagValue::Character(c) => integer::parseInt(&JStr::from_slice(&[*c])).ok(),
        other => other.asInteger().and_then(|v| i32::try_from(v).ok()),
    }.ok_or_else(|| Failure(3, concat!(
        "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: ",
        "Attribute OD not of (or convertible to) type integer"
    ).into()))?;
    Ok(count == 0)
}
