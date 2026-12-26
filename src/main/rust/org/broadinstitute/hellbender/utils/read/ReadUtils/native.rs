//! ReadUtils operations on native HTSJDK reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) fn getOriginalBaseQualities(read: &SAMRecord) -> HtsResult<Option<Vec<u8>>> {
    use crate::queryname_sam::{exception, unsupported};
    use ruhtsjdk::htsjdk::samtools::{SAMTag, SAMTagValue, SAMUtils};
    use std::borrow::Cow;

    // ReadUtils uses GATKRead.getAttributeAsString rather than a strict
    // String cast. Borrow the common OQ:Z value directly from the record.
    let text = match read
        .getAttribute(SAMTag::OQ)
        .map_err(|e| exception(e.className(), e))?
    {
        None => return Ok(None),
        Some(SAMTagValue::String(s)) => Cow::Borrowed(s.as_str()),
        Some(SAMTagValue::ByteArray(v)) => {
            Cow::Owned(String::from_utf8(v.toVec()).map_err(|_| unsupported("non-UTF-8 OQ tag"))?)
        }
        Some(SAMTagValue::Character(v)) => Cow::Owned(String::from_utf16_lossy(&[*v])),
        Some(SAMTagValue::Float(v)) => {
            Cow::Owned(rupicard_jdk::java::lang::double::floatToString(*v))
        }
        Some(v) => Cow::Owned(
            v.asInteger()
                .ok_or_else(|| unsupported("non-byte array OQ tag"))?
                .to_string(),
        ),
    };
    if text.is_empty() {
        return Ok(None);
    }
    SAMUtils::fastqToPhred(text.as_ref()).map_err(|e| exception(e.className(), e))
}

pub const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i32 = i32::MIN;
const DEFAULT_ADAPTOR_SIZE: i32 = 100;

fn hasWellDefinedFragmentSize(read: &SAMRecord) -> HtsResult<bool> {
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
