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
    let errors = crate::instance_method::invoke!(
        read.env,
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

#[cfg(feature = "htsjdk-jni")]
mod clipping {
    use super::CigarElement;
    use crate::{cigar_builder::CigarBuilder, reference_types::HtsResult};
    pub fn revertSoftClips(cigar: &[CigarElement]) -> HtsResult<Vec<CigarElement>> {
        let mut out = CigarBuilder::default();
        for &el in cigar {
            out.add(if el.operator == b'S' {
                CigarElement {
                    operator: b'M',
                    consumes_reference_bases: true,
                    ..el
                }
            } else {
                el
            })?;
        }
        out.make()
    }
    pub fn clipCigar(
        cigar: &[CigarElement],
        start: i32,
        stop: i32,
        clippingOperator: u8,
    ) -> HtsResult<Vec<CigarElement>> {
        if !matches!(clippingOperator, b'H' | b'S') {
            return Err(crate::reference_types::Failure(
                3,
                "java.lang.IllegalArgumentException: Not a clipping operator".into(),
            ));
        }
        let mut out = CigarBuilder::default();
        let mut i = 0;
        for &el in cigar {
            if el.operator == b'H' {
                out.add(el)?;
                continue;
            }
            let end = i + if el.consumes_read_bases { el.length } else { 0 };
            if end <= start || i >= stop {
                if el.consumes_read_bases || (i != start && i != stop) {
                    out.add(el)?;
                }
            } else if el.consumes_read_bases {
                let keep = (if start == 0 { end - stop } else { start - i }).max(0);
                let clipped = CigarElement {
                    length: el.length - keep,
                    operator: clippingOperator,
                    consumes_read_bases: clippingOperator == b'S',
                    consumes_reference_bases: false,
                };
                let kept = CigarElement { length: keep, ..el };
                if start == 0 {
                    out.add(clipped)?;
                    out.add(kept)?;
                } else {
                    out.add(kept)?;
                    out.add(clipped)?;
                }
            }
            i = end;
        }
        out.make()
    }
    pub fn alignmentStartShift(cigar: &[CigarElement], numClipped: i32) -> i32 {
        let mut offset = 0;
        let mut shift = 0;
        for el in cigar {
            let end = offset + if el.consumes_read_bases { el.length } else { 0 };
            if end <= numClipped {
                if el.consumes_reference_bases {
                    shift += el.length;
                }
            } else {
                if el.consumes_reference_bases {
                    shift += numClipped - offset;
                }
                break;
            }
            offset = end;
        }
        shift
    }
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) use clipping::{alignmentStartShift, clipCigar, revertSoftClips};
