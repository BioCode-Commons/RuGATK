//! Native SAMRecord access for read traversals.
use super::{bad_record, HtsResult, SAMRecord};

// SAMRecord::getVariableBinaryRepresentation only returns the original
// non-stale BAM frame. getAttributesBinarySize is the length of its tag tail.
// A complete preceding sequence and quality slice is sufficient for both
// lengths. Fall back to the checked accessors on a truncated or stale frame.
fn pending_lengths(read: &SAMRecord) -> Option<(i32, i32)> {
    let frame = read.getVariableBinaryRepresentation()?;
    let length = usize::try_from(read.getReadLength()).ok()?;
    let tags = usize::try_from(read.getAttributesBinarySize()).ok()?;
    let qualities = frame.len().checked_sub(tags)?.checked_sub(length)?;
    if length == 0 || qualities <= length.div_ceil(2) {
        return None;
    }
    // BAMVariableData::qualities returns NULL_QUALS on a leading 0xff.
    let quality_count = if frame[qualities] == 0xff {
        0
    } else {
        length as i32
    };
    Some((length as i32, quality_count))
}

pub(crate) fn getLength(read: &SAMRecord) -> HtsResult<i32> {
    if let Some((length, _)) = pending_lengths(read) {
        return Ok(length);
    }
    Ok(read
        .tryGetReadBases()
        .map_err(bad_record)?
        .map_or(0, |bases| bases.len() as i32))
}

pub(super) fn getLengthAndQualityCount(read: &SAMRecord) -> HtsResult<(i32, i32)> {
    if let Some(lengths) = pending_lengths(read) {
        return Ok(lengths);
    }
    let length = read
        .tryGetReadBases()
        .map_err(bad_record)?
        .map_or(0, |s| s.len() as i32);
    let qualities = read
        .tryGetBaseQualities()
        .map_err(bad_record)?
        .map_or(0, |s| s.len() as i32);
    Ok((length, qualities))
}

/// For fixed, already validated SAM tags. GATK accepts scalar numeric text
/// and numeric characters in addition to HTSJDK's integral representations.
/// A float's Java spelling always has a decimal point or is non-numeric.
#[allow(non_snake_case)]
pub(crate) fn getAttributeAsInteger(read: &SAMRecord, tag: &'static str) -> HtsResult<Option<i32>> {
    use crate::queryname_sam::{exception, sam_error};
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;
    use rupicard_jdk::java::lang::{integer, j_str::JStr};

    let Some(value) = read.getAttribute(tag).map_err(|e| sam_error(e.into()))? else {
        return Ok(None);
    };
    let n = match value {
        SAMTagValue::String(text) => integer::parseInt(&JStr::from(text.as_str())).ok(),
        SAMTagValue::Character(c) => integer::parseInt(&JStr::from_slice(&[*c])).ok(),
        other => other.asInteger().and_then(|v| i32::try_from(v).ok()),
    };
    n.map(Some).ok_or_else(|| exception(
        "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch",
        format!("Attribute {tag} not of (or convertible to) type integer"),
    ))
}
