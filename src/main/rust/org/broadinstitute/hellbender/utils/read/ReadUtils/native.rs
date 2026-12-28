//! ReadUtils operations on native HTSJDK reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[path = "coordinate.rs"]
mod coordinate;
pub(crate) use coordinate::getReadIndexForReferenceCoordinateInCigar;

// ReadUtils calls GATKRead.getAttributeAsString, not HTSJDK's strict
// String accessor. Borrow normal Z tags and preserve missing vs empty.
pub(crate) fn getQualityTagAsString<'a>(
    read: &'a SAMRecord,
    tag: &'static str,
) -> HtsResult<Option<std::borrow::Cow<'a, str>>> {
    use crate::queryname_sam::{exception, unsupported};
    use ruhtsjdk::htsjdk::samtools::{SAMTag, SAMTagValue};
    use std::borrow::Cow;

    let value = match tag {
        "OQ" => read.getAttribute(SAMTag::OQ),
        "BI" => read.getAttribute(i16::from_le_bytes(*b"BI")),
        "BD" => read.getAttribute(i16::from_le_bytes(*b"BD")),
        _ => read.getAttribute(tag),
    }
    .map_err(|e| exception(e.className(), e))?;
    let text = match value {
        None => return Ok(None),
        Some(SAMTagValue::String(s)) => Cow::Borrowed(s.as_str()),
        Some(SAMTagValue::ByteArray(v)) => Cow::Owned(match String::from_utf8(v.toVec()) {
            Ok(text) => text,
            Err(_) if tag == "OQ" => return Err(unsupported("non-UTF-8 OQ tag")),
            // Java's UTF-8 constructor substitutes U+FFFD. fastqToPhred
            // rejects the first such character, before any following one.
            Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned(),
        }),
        Some(SAMTagValue::Character(v)) => Cow::Owned(String::from_utf16_lossy(&[*v])),
        Some(SAMTagValue::Float(v)) => {
            Cow::Owned(rupicard_jdk::java::lang::double::floatToString(*v))
        }
        // Short[], int[] and float[] produce identity-dependent Java
        // strings. Never substitute an invented quality sequence.
        Some(v) => Cow::Owned(
            v.asInteger()
                .ok_or_else(|| unsupported(&format!("non-byte array {tag} tag")))?
                .to_string(),
        ),
    };
    Ok(Some(text))
}

pub(crate) fn getOriginalBaseQualities(read: &SAMRecord) -> HtsResult<Option<Vec<u8>>> {
    use crate::queryname_sam::exception;
    use ruhtsjdk::htsjdk::samtools::SAMUtils;

    let Some(text) = getQualityTagAsString(read, "OQ")? else {
        return Ok(None);
    };
    if text.is_empty() {
        return Ok(None);
    }
    SAMUtils::fastqToPhred(text.as_ref()).map_err(|e| exception(e.className(), e))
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
    for e in read.getCigar().map_err(sam_error)?.getCigarElements().iter().rev() {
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
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
pub(crate) fn getReadBaseQualityAtReferenceCoordinate(
    read:&SAMRecord, refCoord:i32,
) -> HtsResult<Option<i8>> {
    use crate::queryname_sam::sam_error;
    if refCoord < read.getAlignmentStart() || read.getAlignmentEnd().map_err(sam_error)? < refCoord {
        return Ok(None);
    }
    let offset=getReadIndexForReferenceCoordinate(getSoftStart(read)?, read.getCigar().map_err(sam_error)?,refCoord);
    match offset {
        Some((index,op)) if op.consumesReadBases() => {
            let qualities=read.getBaseQualities().unwrap_or_default();
            let quality=qualities.get(index as usize).ok_or_else(||Failure(3,format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                qualities.len()
            )))?;
            Ok(Some(*quality as i8))
        }
        _ => Ok(None)
    }
}
