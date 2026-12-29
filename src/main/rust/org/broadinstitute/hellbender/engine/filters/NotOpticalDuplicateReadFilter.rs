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
