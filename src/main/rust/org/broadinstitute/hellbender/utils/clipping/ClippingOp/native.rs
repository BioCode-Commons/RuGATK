//! ClippingOp.java, with inclusive, zero-based read coordinates.
#![allow(non_snake_case)]
use crate::queryname_sam::exception;
use crate::failure::HtsResult;

#[derive(Clone, Copy)]
pub(crate) struct ClippingOp {
    pub(crate) start: i32,
    pub(crate) stop: i32,
}

impl ClippingOp {
    pub(crate) fn getLength(self) -> i32 {
        self.stop.wrapping_sub(self.start).wrapping_add(1)
    }

    pub(crate) fn overwriteFromStartToStop(self, dst: &mut [u8], newVal: u8) -> HtsResult<()> {
        let end = self.stop.wrapping_add(1).min(dst.len() as i32);
        if self.start > end {
            return Err(exception("java.lang.IllegalArgumentException",
                format!("fromIndex({}) > toIndex({end})", self.start)));
        }
        if self.start < 0 {
            return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                format!("Array index out of range: {}", self.start)));
        }
        dst[self.start as usize..end as usize].fill(newVal);
        Ok(())
    }
}

use crate::{
    cigar_utils::{self, CigarElement as Element},
    failure::Failure,
    queryname_sam::sam_error,
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator, SAMRecord, SAMTagValue, SAMUtils,
};

pub(crate) fn elements(cigar: &Cigar) -> Vec<Element> {
    iterElements(cigar).collect()
}

pub(crate) fn iterElements(cigar: &Cigar) -> impl ExactSizeIterator<Item = Element> + '_ {
    cigar.getCigarElements().iter().map(|e| {
        let op = e.getOperator();
        Element {
            operator: op.enumToCharacter(),
            length: e.getLength(),
            consumes_read_bases: op.consumesReadBases(),
            consumes_reference_bases: op.consumesReferenceBases(),
        }
    })
}

pub(crate) fn converted(result: HtsResult<Vec<Element>>) -> HtsResult<Cigar> {
    let normalized = result.map_err(|err|
        exception("java.lang.IllegalStateException", err.1)
    )?;
    let mut cigar = Cigar::new();
    for e in normalized {
        let op = CigarOperator::characterToEnum(i32::from(e.operator))?;
        cigar.add(CigarElement::new(e.length, op)?);
    }
    Ok(cigar)
}

pub(crate) fn position(read: &mut SAMRecord, start: i32) -> HtsResult<()> {
    let contig = read.getReferenceName();
    if start < 1 || contig == "*" || !mapped(read) {
        let name = if mapped(read) { contig } else { "null" };
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "contig must be non-null and not equal to *, and start must be >= 1\nContig: {name}\nStart: {start}"
        )));
    }
    read.setAlignmentStart(start);
    read.setReadUnmappedFlag(false);
    Ok(())
}

pub(crate) fn emptyRead(read: &mut SAMRecord) -> HtsResult<()> {
    let rg = read.getAttribute("RG").map_err(|e| exception(e.className(), e))?.cloned();
    read.setReadUnmappedFlag(true);
    read.setMappingQuality(0);
    // ReadUtils.emptyRead sets the literal string. An empty Cigar renders as "*".
    read.setCigarString("");
    read.setReadBases(Vec::new());
    read.setBaseQualities(Vec::new());
    read.clearAttributes();
    if rg.is_some() {
        read.setAttribute("RG", rg).map_err(|e| exception(e.className(), e))?;
    }
    Ok(())
}

// SAMRecordToGATKReadAdapter.hardClipAttributes only considers flow-based
// read groups and per-base values from the FlowBasedRead whitelist.
fn hardClipAttributes(
    read: &mut SAMRecord,
    start: usize,
    length: usize,
    original: usize,
) -> HtsResult<()> {
    let group = read.getReadGroup().map_err(sam_error)?;
    if group.is_none_or(|g| g.getFlowOrder().is_none()) {
        return Ok(());
    }
    let range = start..start + length;
    for tag in ["tp", "kr", "ti", "kh", "kf", "kd", "t0"] {
        use SAMTagValue::*;
        let clipped = match read.getAttribute(tag).map_err(|e| exception(e.className(), e))? {
            Some(ByteArray(a)) if a.len() == original =>
                ByteArray(a.toVec()[range.clone()].to_vec().into()),
            Some(ShortArray(a)) if a.len() == original =>
                ShortArray(a.toVec()[range.clone()].to_vec().into()),
            Some(IntArray(a)) if a.len() == original =>
                IntArray(a.toVec()[range.clone()].to_vec().into()),
            Some(FloatArray(a)) if a.len() == original =>
                FloatArray(a.toVec()[range.clone()].to_vec().into()),
            Some(String(s)) if s.encode_utf16().count() == original => {
                let units: Vec<_> = s.encode_utf16().skip(start).take(length).collect();
                let text = std::string::String::from_utf16(&units).map_err(|_| Failure(
                    69, "ClipReads cannot encode an unpaired UTF-16 surrogate in a flow tag".into(),
                ))?;
                String(text)
            }
            _ => continue,
        };
        read.setAttribute(tag, Some(clipped)).map_err(|e| exception(e.className(), e))?;
    }
    Ok(())
}

fn baseIndelQualities(read: &mut SAMRecord, start: usize, length: usize) -> HtsResult<()> {
    if !read.hasAttribute("BI").map_err(|e| exception(e.className(), e))?
        && !read.hasAttribute("BD").map_err(|e| exception(e.className(), e))?
    {
        return Ok(());
    }
    let clipped = |tag: &'static str| -> HtsResult<String> {
        let Some(text) = crate::read_utils_native::getQualityTagAsString(read, tag)? else {
            // ReadUtils.DEFAULT_INSERTION_DELETION_QUAL is Q45.
            return Ok("N".repeat(length));
        };
        let end = start + length;
        let beyond = |n: usize| {
            exception("java.lang.ArrayIndexOutOfBoundsException", format!(
                "arraycopy: last source index {end} out of bounds for byte[{n}]"
            ))
        };
        // On printable FASTQ bytes encoding reverses decoding exactly.
        // Check the entire original value, including any discarded ends.
        if text.as_bytes().iter().all(|b| (33..=126).contains(b)) {
            return text.get(start..end).map(str::to_owned).ok_or_else(|| beyond(text.len()));
        }
        let values = SAMUtils::fastqToPhred(text.as_ref())
            .map_err(|e| exception(e.className(), e))?.unwrap_or_default();
        let range = values.get(start..end).ok_or_else(|| beyond(values.len()))?;
        Ok(SAMUtils::phredToFastq(range)
            .map_err(|e| exception(e.className(), e))?.unwrap_or_default())
    };
    // Match ClippingOp: read both inputs before updating either attribute.
    let ins = clipped("BI")?;
    let del = clipped("BD")?;
    for (tag, value) in [("BI", ins), ("BD", del)] {
        read.setAttribute(tag, Some(SAMTagValue::String(value)))
            .map_err(|e| exception(e.className(), e))?;
    }
    Ok(())
}

impl ClippingOp {
    pub(crate) fn checkQualities(qualities: &[u8]) -> HtsResult<()> {
        if let Some(&q) = qualities.iter().find(|q| **q > i8::MAX as u8) {
            return Err(exception("java.lang.IllegalArgumentException",
                format!("Base quality score {} is invalid", q as i8)));
        }
        Ok(())
    }

    pub(crate) fn applySoftClipBases(self, read: &mut SAMRecord) -> HtsResult<()> {
        if !mapped(read) {
            return Err(exception("java.lang.IllegalArgumentException",
                "Read Clipper cannot soft clip unmapped reads"));
        }
        let len = read.getReadLength();
        if len <= 2 {
            return Ok(());
        }
        let myStop = self.stop.min(self.start.wrapping_add(len).wrapping_sub(2));
        if self.start > 0 && myStop != len - 1 {
            return Err(exception("java.lang.IllegalStateException", format!(
                "Cannot apply soft clipping operator to the middle of a read: {} to be clipped at {}-{myStop}",
                read.getReadName().unwrap_or("null"), self.start
            )));
        }
        let old = elements(read.getCigar().map_err(sam_error)?);
        let cigar = converted(cigar_utils::clipCigar(&old, self.start, myStop + 1, b'S'))?;
        let shift = if self.start == 0 {
            cigar_utils::alignmentStartShift(&old, self.stop + 1)
        } else {
            0
        };
        read.setCigar(cigar);
        position(read, read.getAlignmentStart().wrapping_add(shift))
    }

    pub(crate) fn applyRevertSoftClippedBases(read: &mut SAMRecord) -> HtsResult<()> {
        if read.getReadLength() == 0 {
            return Ok(());
        }
        let original = read.getCigar().map_err(sam_error)?;
        let elems = original.getCigarElements();
        if !elems.first().is_some_and(|e| e.getOperator().isClipping())
            && !elems.last().is_some_and(|e| e.getOperator().isClipping())
        {
            return Ok(());
        }
        let mut start = if mapped(read) { read.getAlignmentStart() } else { 0 };
        for elem in elems {
            match elem.getOperator() {
                CigarOperator::S => start = start.wrapping_sub(elem.getLength()),
                CigarOperator::H => {}
                _ => break,
            }
        }
        let cigar = converted(cigar_utils::revertSoftClips(&elements(original)))?;
        read.setCigar(cigar);
        if start > 0 {
            return position(read, start);
        }
        position(read, 1)?;
        ClippingOp { start: 0, stop: start.wrapping_neg() }.applyHardClipBases(read)?;
        if mapped(read) {
            position(read, 1)?;
        }
        Ok(())
    }

    pub(crate) fn applyHardClipBases(self, read: &mut SAMRecord) -> HtsResult<()> {
        self.applyHardClipBasesWithBuffer(read, None)
    }

    pub(crate) fn applyHardClipBasesWithBuffer(
        self,
        read: &mut SAMRecord,
        scratch: Option<&mut Vec<u8>>,
    ) -> HtsResult<()> {
        let len = read.getReadLength();
        let next = len.wrapping_sub(self.getLength());
        if next == 0 {
            return emptyRead(read);
        }
        if next < 0 {
            return Err(exception("java.lang.NegativeArraySizeException", next));
        }
        let shiftStart = self.start == 0;
        let (newCigar, shift) = if mapped(read) {
            let old = elements(read.getCigar().map_err(sam_error)?);
            let cigar = converted(cigar_utils::clipCigar(&old, self.start, self.stop + 1, b'H'))?;
            let shift = shiftStart.then(|| cigar_utils::alignmentStartShift(&old, self.stop + 1));
            (cigar, shift)
        } else {
            (Cigar::new(), None)
        };
        let offset = if shiftStart { (self.stop + 1) as usize } else { 0 };
        let n = next as usize;
        // Retain packed bases and tags when their logical values are
        // unchanged. CIGAR and position are computed by the same code.
        let newCigar = if let Some(buf) = scratch.filter(|_| shiftStart || self.stop + 1 == len) {
            match read.try_trim_bam_for_output(offset, n, newCigar, buf) {
                Ok(()) => {
                    if let Some(delta) = shift {
                        position(read, read.getAlignmentStart().wrapping_add(delta))?;
                    }
                    return Ok(());
                }
                Err(cigar) => cigar,
            }
        } else {
            newCigar
        };
        let slice = |buf: &[u8]| {
            buf.get(offset..offset + n).map(<[u8]>::to_vec).ok_or_else(|| {
                exception("java.lang.ArrayIndexOutOfBoundsException", format!(
                    "arraycopy: last source index {} out of bounds for byte[{}]", offset + n, buf.len()
                ))
            })
        };
        let bases = slice(read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default())?;
        let quals = slice(read.tryGetBaseQualities().map_err(sam_error)?.unwrap_or_default())?;
        hardClipAttributes(read, offset, n, len as usize)?;
        Self::checkQualities(&quals)?;
        read.setBaseQualities(quals);
        read.setReadBases(bases);
        read.setCigar(newCigar);
        if let Some(delta) = shift {
            position(read, read.getAlignmentStart().wrapping_add(delta))?;
        }
        baseIndelQualities(read, offset, n)
    }
}
