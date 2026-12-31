//! ReadUtils operations on native HTSJDK reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};

#[path = "ReadUtils/coordinate.rs"]
mod coordinate;
pub(crate) use coordinate::getReadIndexForReferenceCoordinateInCigar;

// ReadUtils calls GATKRead.getAttributeAsString, not HTSJDK's strict
// String accessor. Borrow normal Z tags and preserve missing vs empty.
pub(crate) fn getAttributeAsString<'a>(
    read: &'a SAMRecord,
    tag: &str,
) -> HtsResult<Option<std::borrow::Cow<'a, str>>> {
    use crate::queryname_sam::exception;
    use ruhtsjdk::htsjdk::samtools::SAMTag;

    let value = match tag {
        "OQ" => read.getAttribute(SAMTag::OQ),
        "MI" => read.getAttribute(SAMTag::MI),
        _ => read.getAttribute(tag),
    }
    .map_err(|e| exception(e.className(), e))?;
    mapAttributeAsString(
        value,
        tag,
        |s| s,
        |n| std::borrow::Cow::Owned(n.to_string()),
    )
}

// An integral attribute renders as canonical decimal text. Allow a caller
// that immediately parses that text as an integer to skip the round trip,
// while sharing all non-integer rendering rules.
pub(crate) fn mapAttributeAsString<'a, T>(
    value: Option<&'a SAMTagValue>,
    tag: &str,
    text: impl FnOnce(std::borrow::Cow<'a, str>) -> T,
    decimal: impl FnOnce(i64) -> T,
) -> HtsResult<Option<T>> {
    use crate::queryname_sam::unsupported;
    use std::borrow::Cow;

    let rendered = match value {
        None => return Ok(None),
        Some(SAMTagValue::String(s)) => Cow::Borrowed(s.as_str()),
        Some(SAMTagValue::ByteArray(v)) => Cow::Owned(match String::from_utf8(v.toVec()) {
            Ok(text) => text,
            Err(_) if tag == "OQ" => return Err(unsupported("non-UTF-8 OQ tag")),
            // The String(byte[], UTF_8) constructor substitutes U+FFFD.
            Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned(),
        }),
        Some(SAMTagValue::Character(v)) => Cow::Owned(String::from_utf16_lossy(&[*v])),
        Some(SAMTagValue::Float(v)) => {
            Cow::Owned(rupicard_jdk::java::lang::double::floatToString(*v))
        }
        // Short[], int[] and float[] produce identity-dependent Java
        // strings. Never substitute an invented quality sequence.
        Some(v) => {
            let n = v
                .asInteger()
                .ok_or_else(|| unsupported(&format!("non-byte array {tag} tag")))?;
            return Ok(Some(decimal(n)));
        }
    };
    Ok(Some(text(rendered)))
}

pub(crate) fn getOriginalBaseQualities(read: &SAMRecord) -> HtsResult<Option<Vec<u8>>> {
    use crate::queryname_sam::exception;
    use ruhtsjdk::htsjdk::samtools::SAMUtils;

    let Some(text) = getAttributeAsString(read, "OQ")? else {
        return Ok(None);
    };
    if text.is_empty() {
        return Ok(None);
    }
    SAMUtils::fastqToPhred(text.as_ref()).map_err(|e| exception(e.className(), e))
}

const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;

fn indelQualities(
    read: &SAMRecord,
    tag: &'static str,
    knownCount: Option<usize>,
) -> HtsResult<Vec<u8>> {
    use crate::queryname_sam::exception;
    use ruhtsjdk::htsjdk::samtools::SAMUtils;
    let text = getAttributeAsString(read, tag)?;
    let qualities =
        SAMUtils::fastqToPhred(text.as_deref()).map_err(|e| exception(e.className(), e))?;
    Ok(qualities.unwrap_or_else(|| {
        let count = knownCount.unwrap_or_else(|| read.getBaseQualities().unwrap_or_default().len());
        vec![DEFAULT_INSERTION_DELETION_QUAL; count]
    }))
}

pub(crate) fn getBaseInsertionQualities(
    read: &SAMRecord,
    count: Option<usize>,
) -> HtsResult<Vec<u8>> {
    indelQualities(read, "BI", count)
}

pub(crate) fn getBaseDeletionQualities(
    read: &SAMRecord,
    count: Option<usize>,
) -> HtsResult<Vec<u8>> {
    indelQualities(read, "BD", count)
}

fn setIndelQualities(read: &mut SAMRecord, tag: &'static str, qualities: &[u8]) -> HtsResult<()> {
    use crate::queryname_sam::{exception, sam_error};
    use ruhtsjdk::htsjdk::samtools::SAMUtils;
    let text = SAMUtils::phredToFastq(qualities)
        .map_err(|e| exception(e.className(), e))?
        .unwrap_or_default();
    read.setAttribute(tag, SAMTagValue::String(text))
        .map_err(|e| sam_error(e.into()))
}

pub(crate) fn setDeletionBaseQualities(read: &mut SAMRecord, qualities: &[u8]) -> HtsResult<()> {
    setIndelQualities(read, "BD", qualities)
}

pub(crate) fn setInsertionBaseQualities(read: &mut SAMRecord, qualities: &[u8]) -> HtsResult<()> {
    setIndelQualities(read, "BI", qualities)
}

pub const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i32 = i32::MIN;

/// Soft clips consume reference span in this coordinate system. For a
/// deletion or skipped reference region the offset denotes the next base.
pub(crate) fn getReadIndexForReferenceCoordinate(
    soft_start: i32,
    cigar: &ruhtsjdk::htsjdk::samtools::Cigar,
    target: i32,
) -> Option<(i32, ruhtsjdk::htsjdk::samtools::CigarOperator)> {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    if target < soft_start {
        return None;
    }
    let mut start = soft_start;
    let mut offset = 0i32;
    for e in cigar.getCigarElements() {
        let op = e.getOperator();
        let length = e.getLength();
        if op.consumesReferenceBases() || op == CigarOperator::S {
            let stop = start.wrapping_add(length);
            if start <= target && target < stop {
                return Some((
                    if op.consumesReadBases() {
                        offset.wrapping_add(target.wrapping_sub(start))
                    } else {
                        offset
                    },
                    op,
                ));
            }
            start = stop;
        }
        if op.consumesReadBases() {
            offset = offset.wrapping_add(length);
        }
    }
    None
}
const DEFAULT_ADAPTOR_SIZE: i32 = 100;

pub(crate) fn hasWellDefinedFragmentSize(read: &SAMRecord) -> HtsResult<bool> {
    let flags = read.getFlags();
    let fragmentLength = read.getInferredInsertSize();
    if fragmentLength == 0
        || flags & 1 == 0
        || !mapped(read)
        || flags & 8 != 0
        || read.getMateReferenceName() == "*"
        || read.getMateAlignmentStart() == 0
    {
        return Ok(false);
    }
    let reverse = flags & 16 != 0;
    if reverse == (flags & 32 != 0) {
        return Ok(false);
    }
    let mate = read.getMateAlignmentStart();
    Ok(if reverse {
        read.getAlignmentEnd()
            .map_err(|e| Failure(3, e.to_string()))?
            > mate
    } else {
        read.getAlignmentStart() <= mate.wrapping_add(fragmentLength)
    })
}

pub(crate) fn getAdaptorBoundary(read: &SAMRecord) -> HtsResult<i32> {
    if !hasWellDefinedFragmentSize(read)? {
        return Ok(CANNOT_COMPUTE_ADAPTOR_BOUNDARY);
    }
    Ok(if read.getFlags() & 16 != 0 {
        read.getMateAlignmentStart().wrapping_sub(1)
    } else {
        read.getAlignmentStart()
            .wrapping_add(read.getInferredInsertSize().wrapping_abs())
    })
}

pub(crate) fn isBaseInsideAdaptor(read: &SAMRecord, boundary: i32, position: i32) -> bool {
    // ReadUtils compares the signed fragment length, including on reverse reads.
    if boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY
        || read.getInferredInsertSize() > DEFAULT_ADAPTOR_SIZE
    {
        return false;
    }
    if read.getFlags() & 16 != 0 {
        position <= boundary
    } else {
        position >= boundary
    }
}

pub(crate) fn getSoftStart(read: &SAMRecord) -> HtsResult<i32> {
    use crate::queryname_sam::sam_error;
    use ruhtsjdk::htsjdk::samtools::CigarOperator as Op;
    let mut start = read.getAlignmentStart();
    for e in read.getCigar().map_err(sam_error)?.getCigarElements() {
        match e.getOperator() {
            Op::S => start = start.wrapping_sub(e.getLength()),
            Op::H => {}
            _ => break,
        }
    }
    Ok(start)
}

pub(crate) fn getSoftEnd(read: &SAMRecord) -> HtsResult<i32> {
    use crate::queryname_sam::sam_error;
    use ruhtsjdk::htsjdk::samtools::CigarOperator as Op;
    let end = read.getAlignmentEnd().map_err(sam_error)?;
    let mut stop = end;
    for e in read
        .getCigar()
        .map_err(sam_error)?
        .getCigarElements()
        .iter()
        .rev()
    {
        match e.getOperator() {
            Op::S => stop = stop.wrapping_add(e.getLength()),
            Op::H => {}
            _ => return Ok(stop),
        }
    }
    Ok(end)
}

/// Quality at an aligned reference base. Deletions and reference skips
/// have a read offset but no corresponding quality.
pub(crate) fn getReadBaseQualityAtReferenceCoordinate(
    read: &SAMRecord,
    refCoord: i32,
) -> HtsResult<Option<i8>> {
    use crate::queryname_sam::sam_error;
    if refCoord < read.getAlignmentStart() || read.getAlignmentEnd().map_err(sam_error)? < refCoord
    {
        return Ok(None);
    }
    let offset = getReadIndexForReferenceCoordinate(
        getSoftStart(read)?,
        read.getCigar().map_err(sam_error)?,
        refCoord,
    );
    match offset {
        Some((index, op)) if op.consumesReadBases() => {
            let qualities = read.getBaseQualities().unwrap_or_default();
            let quality=qualities.get(index as usize).ok_or_else(||Failure(3,format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                qualities.len()
            )))?;
            Ok(Some(*quality as i8))
        }
        _ => Ok(None),
    }
}

/// ReadUtils.isF2R1. An unpaired read is never first of pair.
pub(crate) fn isF2R1(read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> bool {
    let flags = read.getFlags();
    (flags & 0x10 != 0) == (flags & 0x41 == 0x41)
}

/// SAM floating-point fields cannot use the metrics-file placeholders.
pub(crate) fn parseFloatAttribute(text: &str) -> Option<f32> {
    if matches!(text, "?" | "-?") {
        return None;
    }
    ruhtsjdk::htsjdk::samtools::util::FormatUtil::new()
        .parseFloat(text)
        .ok()
}
pub(crate) fn asFloatAttribute(value: &SAMTagValue) -> Option<f32> {
    match value {
        SAMTagValue::Float(x) => Some(*x),
        SAMTagValue::String(s) => parseFloatAttribute(s),
        SAMTagValue::Character(c) if (48..=57).contains(c) => Some(f32::from(*c - 48)),
        // Direct integer rounding agrees with parsing its exact
        // decimal expansion as a Java float.
        other => other.asInteger().map(|v| v as f32),
    }
}
