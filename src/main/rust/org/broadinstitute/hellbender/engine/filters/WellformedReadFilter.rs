//! WellformedReadFilter.createFilter in GATK 4.7.0.0 predicate order.
use super::{
    adapter::getLengthAndQualityCount, bad_record, HtsResult, SAMRecord, SAMSequenceDictionary,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMTag};

pub(crate) fn mapped(read: &SAMRecord) -> bool {
    !read.getReadUnmappedFlag() && read.getReferenceName() != "*" && read.getAlignmentStart() != 0
}

pub(super) fn has_read_group(read: &SAMRecord) -> HtsResult<bool> {
    // GATKRead checks the RG tag itself, not its presence in the header.
    if let Some(present) = read.checked_group_present() {
        return Ok(present);
    }
    match read.pending_group_and_program() {
        Some((group, _)) => Ok(group.is_some()),
        None => Ok(read
            .getStringAttribute(SAMTag::RG)
            .map_err(bad_record)?
            .is_some()),
    }
}

// A single positive full-length M consumes the same number of read and
// reference bases, contains no skipped region, and cannot be a CG sentinel.
// Use this only while the local BAM frame is still intact. Avoid decoding a
// Cigar and discarding it on records rejected by subsequent mate filters.
pub(super) fn single_match_quality_count(read: &SAMRecord) -> Option<bool> {
    use ruhtsjdk::htsjdk::samtools::ValidationStringency;
    if read.getValidationStringency() != ValidationStringency::SILENT {
        return None;
    }
    let frame = read.getVariableBinaryRepresentation()?;
    if frame.len() > i32::MAX as usize || read.getCigarLength().ok()? != 1 {
        return None;
    }
    let length = usize::try_from(read.getReadLength()).ok()?;
    if length == 0 || length > 0x0fff_ffff {
        return None;
    }
    let tags = usize::try_from(read.getAttributesBinarySize()).ok()?;
    let qualities = frame.len().checked_sub(tags)?.checked_sub(length)?;
    let bases = qualities.checked_sub(length.div_ceil(2))?;
    let name = bases.checked_sub(4)?;
    if !(2..=255).contains(&name) || frame[name - 1] != 0 {
        return None;
    }
    let word = u32::from_le_bytes(frame[name..bases].try_into().ok()?);
    if word != (length as u32) << 4 {
        return None;
    }
    Some(frame[qualities] != 0xff)
}

pub(super) fn test(read: &SAMRecord, dict: &SAMSequenceDictionary) -> HtsResult<bool> {
    let aligned = mapped(read);
    let single = if aligned {
        single_match_quality_count(read)
    } else {
        None
    };
    if aligned {
        let start = read.getAlignmentStart();
        if start <= 0
            || single.is_none()
                && read
                    .getAlignmentEnd()
                    .map_err(super::alignment_end_failure)?
                    .wrapping_sub(start)
                    .wrapping_add(1)
                    < 0
        {
            return Ok(false);
        }
        // ReadUtils resolves the contig in the filter's header. Spark
        // alignments may be headerless. Reuse a cached numeric index only
        // when both sequence dictionaries are the same object.
        let contig = if read.getHeader().is_some_and(|h| std::ptr::eq(h.getSequenceDictionary(), dict)) {
            dict.getSequenceByIndex(read.getReferenceIndex().map_err(bad_record)?)
        } else {
            dict.getSequence(read.getReferenceName())
        };
        let Some(contig) = contig else {
            return Ok(false);
        };
        if start > contig.getSequenceLength() {
            return Ok(false);
        }
    }
    if !has_read_group(read)? {
        return Ok(false);
    }
    if let Some(has_qualities) = single {
        return Ok(has_qualities);
    }
    let (length, qualities) = getLengthAndQualityCount(read)?;
    if length != qualities {
        return Ok(false);
    }
    if !aligned && length == 0 {
        return Ok(false);
    }
    let cigar = read.getCigar().map_err(bad_record)?;
    Ok((!aligned || cigar.getReadLength() == length)
        && length > 0
        && !cigar.containsOperator(CigarOperator::N))
}
