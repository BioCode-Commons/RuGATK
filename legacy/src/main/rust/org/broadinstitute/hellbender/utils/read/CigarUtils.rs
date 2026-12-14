//! Corresponds to GATK 4.7.0.0 CigarUtils.
#![allow(non_snake_case)]

use crate::alignment_utils::AlignmentError;

/// CigarElement length, operator and its two consumption flags obtained from HTSJDK.
#[derive(Clone, Copy, Debug)]
pub struct CigarElement {
    pub length: i32,
    pub operator: u8,
    pub consumes_read_bases: bool,
    pub consumes_reference_bases: bool,
}

pub fn countRefBasesAndSoftClips(
    elems: &[CigarElement],
    start: i32,
    end: i32,
) -> Result<i32, AlignmentError> {
    countRefBasesAndMaybeAlsoClips(elems, start, end, true, false)
}

fn countRefBasesAndMaybeAlsoClips(
    elems: &[CigarElement],
    start: i32,
    end: i32,
    include_soft_clips: bool,
    include_hard_clips: bool,
) -> Result<i32, AlignmentError> {
    if start < 0 || start > end || end as usize > elems.len() {
        return Err(AlignmentError::IllegalArgument(format!(
            "invalid index:0 -{}",
            elems.len()
        )));
    }
    let mut total: i32 = 0;
    for elem in &elems[start as usize..end as usize] {
        if elem.consumes_reference_bases
            || (include_soft_clips && elem.operator == b'S')
            || (include_hard_clips && elem.operator == b'H')
        {
            total = total.wrapping_add(elem.length);
        }
    }
    Ok(total)
}

#[cfg(feature = "htsjdk-jni")]
use crate::{reference_types::HtsResult, sam_record_read::ReadData};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::JObject;

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn isGood(read: &mut ReadData) -> HtsResult<bool> {
    let cigar = read.getCigar()?;
    let errors = read
        .env
        .call_method(
            &cigar,
            "isValid",
            "(Ljava/lang/String;J)Ljava/util/List;",
            &[(&JObject::null()).into(), (-1_i64).into()],
        )?
        .l()?;
    if !errors.is_null() {
        return Ok(false);
    }
    let elements = read.getCigarElements()?;
    let mut previous_indel = false;
    for (op, _) in &elements {
        let indel = matches!(op.as_str(), "I" | "D");
        if previous_indel && indel {
            return Ok(false);
        }
        previous_indel = indel;
    }
    let mut unclipped = elements
        .iter()
        .filter(|e| !matches!(e.0.as_str(), "H" | "S"));
    Ok(!unclipped.clone().next().is_some_and(|e| e.0 == "D")
        && !unclipped.next_back().is_some_and(|e| e.0 == "D"))
}
