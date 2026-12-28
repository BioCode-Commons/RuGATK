//! Corresponds to GATK 4.7.0.0 CigarUtils.
#![allow(non_snake_case)]

use crate::alignment_utils::AlignmentError;
#[cfg(feature = "jvm-free")]
use crate::tail::Tail;
#[cfg(feature = "jvm-free")]
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator};

/// CigarElement length, operator and its two consumption flags obtained from HTSJDK.
#[derive(Clone, Copy, Debug)]
pub struct CigarElement {
    pub length: i32,
    pub operator: u8,
    pub consumes_read_bases: bool,
    pub consumes_reference_bases: bool,
}

#[cfg(feature = "jvm-free")]
pub fn invertCigar(cigar: &Cigar) -> Cigar {
    Cigar::fromCigarElements(cigar.getCigarElements().iter().rev().cloned().collect())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn buildNativeCigar(
    elements: impl IntoIterator<Item = CigarElement>,
) -> HtsResult<Cigar> {
    use crate::{cigar_builder::CigarBuilder, failure::Failure};
    let invalid = |e: Failure| Failure(3, format!("java.lang.IllegalStateException: {}", e.1));
    let mut builder = CigarBuilder::new(true);
    for element in elements {
        builder.add(element).map_err(invalid)?;
    }
    crate::clipping_op_native::converted(Ok(builder.make().map_err(invalid)?))
}

#[cfg(feature = "jvm-free")]
pub fn convertTerminalInsertionToSoftClip(cigar: &Cigar) -> HtsResult<Cigar> {
    let elements = cigar.getCigarElements();
    if elements.len() < 2 {
        return Ok(cigar.clone());
    }
    // Test neighbors in the original CIGAR, before the builder merges runs.
    buildNativeCigar(elements.iter().enumerate().map(|(i, e)| {
        let op = e.getOperator();
        let clipped = op == CigarOperator::I
            && (i == 0 || i + 1 == elements.len()
                || elements[i - 1].getOperator().isClipping()
                || elements[i + 1].getOperator().isClipping());
        operation(if clipped { b'S' } else { op.enumToCharacter() }, e.getLength())
    }))
}

#[cfg(feature = "jvm-free")]
pub fn computeAssociatedDistOnRead(
    cigar: &Cigar, start: i32, refDist: i32, backward: bool,
) -> Result<i32, AlignmentError> {
    if refDist <= 0 || start <= 0 {
        return Err(AlignmentError::IllegalArgument(format!(
            "start {start} or distance {refDist} is non-positive."
        )));
    }
    let skip = if backward { cigar.getReadLength().wrapping_sub(start) } else { start - 1 };
    let (mut read, mut reference) = (0i32, 0i32);
    let elements = cigar.getCigarElements();
    for i in 0..elements.len() {
        let index = if backward { elements.len() - 1 - i } else { i };
        let element = &elements[index];
        let op = element.getOperator();
        let before = read;
        if op.consumesReadBases() {
            read = read.wrapping_add(element.getLength());
        }
        if read <= skip {
            continue;
        }
        if op.consumesReferenceBases() {
            let skipped = skip.wrapping_sub(before).max(0);
            reference = reference.wrapping_add(element.getLength().wrapping_sub(skipped));
        }
        if reference >= refDist {
            let excess = if op.consumesReadBases() { reference - refDist } else { 0 };
            return Ok(read.wrapping_sub(skip).wrapping_sub(excess));
        }
    }
    Err(AlignmentError::IllegalArgument(format!(
        "Cigar {cigar}does not contain at least {refDist} reference bases past red start {start}."
    )))
}

#[cfg(feature = "jvm-free")]
pub fn countUnclippedReadBases(cigar: &Cigar) -> i32 {
    cigar.getCigarElements().iter()
        .filter(|e| e.getOperator().isClipping() || e.getOperator().consumesReadBases())
        .fold(0i32, |n, e| n.wrapping_add(e.getLength()))
}

/// GATK counts only the contiguous run of H/S at the selected end, even
/// when the other kind of clip is interleaved with the one being counted.
#[cfg(feature = "jvm-free")]
pub fn countClippedBases(
    cigar: &Cigar, tail: Tail, typeOfClip: CigarOperator,
) -> Result<i32, AlignmentError> {
    if !typeOfClip.isClipping() {
        return Err(AlignmentError::IllegalArgument(
            "typeOfClip must be a clipping operator".into(),
        ));
    }
    let elements = cigar.getCigarElements();
    if elements.len() < 2 {
        if elements.len() == 1 && !elements[0].getOperator().isClipping() {
            return Ok(0);
        }
        return Err(AlignmentError::IllegalArgument(
            "cigar is empty or completely clipped.".into(),
        ));
    }
    let mut result = 0i32;
    for n in 0..elements.len() {
        let i = if tail == Tail::LEFT { n } else { elements.len() - 1 - n };
        let e = &elements[i];
        if !e.getOperator().isClipping() {
            return Ok(result);
        }
        if e.getOperator() == typeOfClip {
            result = result.wrapping_add(e.getLength());
        }
    }
    Err(AlignmentError::IllegalArgument(format!(
        "Input cigar {cigar} is completely clipped."
    )))
}

#[cfg(feature = "jvm-free")]
pub fn countClippedBasesForTail(cigar: &Cigar, tail: Tail) -> Result<i32, AlignmentError> {
    Ok(countClippedBases(cigar, tail, CigarOperator::SOFT_CLIP)?
        .wrapping_add(countClippedBases(cigar, tail, CigarOperator::HARD_CLIP)?))
}

#[cfg(feature = "jvm-free")]
pub fn countClippedBasesForType(cigar: &Cigar, op: CigarOperator) -> Result<i32, AlignmentError> {
    Ok(countClippedBases(cigar, Tail::LEFT, op)?
        .wrapping_add(countClippedBases(cigar, Tail::RIGHT, op)?))
}

#[cfg(feature = "jvm-free")]
pub fn countAllClippedBases(cigar: &Cigar) -> Result<i32, AlignmentError> {
    Ok(countClippedBasesForTail(cigar, Tail::LEFT)?
        .wrapping_add(countClippedBasesForTail(cigar, Tail::RIGHT)?))
}

#[cfg(feature = "jvm-free")]
#[inline]
pub fn countAlignedBases(cigar: &Cigar) -> i32 {
    cigar.getCigarElements().iter()
        .filter(|e| e.getOperator().isAlignment())
        .fold(0i32, |n, e| n.wrapping_add(e.getLength()))
}

pub fn countRefBasesAndClips(
    elems: &[CigarElement], start: i32, end: i32,
) -> Result<i32, AlignmentError> {
    countRefBasesAndMaybeAlsoClips(elems, start, end, true, true)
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

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
use crate::failure::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use crate::sam_record_read::ReadData;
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

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
mod clipping {
    use super::CigarElement;
    use crate::{cigar_builder::CigarBuilder, failure::HtsResult};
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
            return Err(crate::failure::Failure(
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
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub(crate) use clipping::{alignmentStartShift, clipCigar, revertSoftClips};

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub(crate) fn operation(operator: u8, length: i32) -> CigarElement {
    CigarElement {
        operator,
        length,
        consumes_reference_bases: matches!(operator, b'M' | b'D' | b'N' | b'=' | b'X'),
        consumes_read_bases: matches!(operator, b'M' | b'I' | b'S' | b'=' | b'X'),
    }
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
fn isSWFailure(alignment: &crate::smith_waterman::Alignment) -> bool {
    alignment.alignment_offset > 0
        || alignment
            .cigar
            .iter()
            .any(|e| e.operator == crate::smith_waterman::Operator::SoftClip)
}

/// Align an assembly path to the reference. Terminal deletion counts survive
/// both removal of the N padding and left alignment of the remaining indels.
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub fn calculateCigar(
    refSeq: &[u8],
    altSeq: &[u8],
    parameters: crate::smith_waterman::Parameters,
    strategy: crate::smith_waterman::OverhangStrategy,
) -> HtsResult<Option<Vec<CigarElement>>> {
    calculateCigarWithAligner(refSeq, altSeq, |r, a| {
        crate::smith_waterman::align(r, a, parameters, strategy).map_err(|msg| {
            crate::failure::Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
        })
    })
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub(crate) fn calculateCigarWithAligner(
    refSeq: &[u8],
    altSeq: &[u8],
    align: impl FnOnce(&[u8], &[u8]) -> HtsResult<crate::smith_waterman::Alignment>,
) -> HtsResult<Option<Vec<CigarElement>>> {
    use crate::{
        alignment_utils::{leftAlignIndels, trimCigarByBases},
        smith_waterman::Operator,
    };
    if altSeq.is_empty() {
        return Ok(Some(vec![operation(b'D', refSeq.len() as i32)]));
    }
    if refSeq == altSeq {
        return Ok(Some(vec![operation(b'M', refSeq.len() as i32)]));
    }
    const SW_PAD: &[u8] = b"NNNNNNNNNN";
    let pad = |s: &[u8]| [SW_PAD, s, SW_PAD].concat();
    let sw = align(&pad(refSeq), &pad(altSeq))?;
    if isSWFailure(&sw) {
        return Ok(None);
    }
    let raw: Vec<_> = sw
        .cigar
        .iter()
        .map(|el| {
            operation(
                match el.operator {
                    Operator::Match => b'M',
                    Operator::Insertion => b'I',
                    Operator::Deletion => b'D',
                    Operator::SoftClip => b'S',
                },
                el.length as i32,
            )
        })
        .collect();
    let start = SW_PAD.len() as i32;
    let mut trimmed = trimCigarByBases(&raw, start, start + altSeq.len() as i32 - 1)?;
    if trimmed.trailing > 0 {
        trimmed.cigar.push(operation(b'D', trimmed.trailing));
    }
    let mut aligned = leftAlignIndels(&trimmed.cigar, refSeq, altSeq, trimmed.leading)?;
    let leading = trimmed.leading + aligned.leading;
    if leading > 0 {
        aligned.cigar.insert(0, operation(b'D', leading))
    }
    if aligned.trailing > 0 {
        aligned.cigar.push(operation(b'D', aligned.trailing))
    }
    Ok(Some(aligned.cigar))
}
