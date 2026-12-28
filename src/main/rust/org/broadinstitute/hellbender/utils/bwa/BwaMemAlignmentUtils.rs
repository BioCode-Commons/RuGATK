//! BwaMemAlignmentUtils, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleReverseComplement,
    bwa_mem_alignment::BwaMemAlignment,
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator, SAMFileHeader, SAMFlag, SAMReadGroupRecord, SAMRecord,
    SAMTagValue, TextCigarCodec,
};
use std::{collections::HashMap, sync::Arc};

fn invalid(message: String) -> Failure {
    exception("java.lang.IllegalArgumentException", message)
}
fn reference(names: &[String], index: i32) -> HtsResult<&str> {
    names
        .get(index as usize)
        .map(String::as_str)
        .ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", names.len()),
            )
        })
}

fn setAttribute(
    record: &mut SAMRecord,
    key: &[u8; 2],
    value: Option<SAMTagValue>,
) -> HtsResult<()> {
    record
        .setAttribute(i16::from_le_bytes(*key), value)
        .map_err(|e| exception(e.className(), e))
}

// Arrays.copyOfRange zero-fills the part beyond the source.
fn copyOfRange(src: &[u8], from: i32, to: i32) -> HtsResult<Vec<u8>> {
    let length = to.wrapping_sub(from);
    if length < 0 {
        return Err(invalid(format!("{from} > {to}")));
    }
    let Some(tail) = src.get(from as usize..) else {
        return Err(exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!(
                "arraycopy: source index {from} out of bounds for byte[{}]",
                src.len()
            ),
        ));
    };
    let length = length as usize;
    let mut result = vec![0; length];
    let n = length.min(tail.len());
    result[..n].copy_from_slice(&tail[..n]);
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
pub fn applyAlignment(
    readName: &str,
    basesArg: &[u8],
    qualsArg: Option<&[u8]>,
    readGroup: Option<&str>,
    alignment: &BwaMemAlignment,
    refNames: &[String],
    header: &Arc<SAMFileHeader>,
    softClipAlts: bool,
    alwaysGenerateASandXS: bool,
) -> HtsResult<SAMRecord> {
    let mut samRecord = SAMRecord::new(Arc::clone(header));
    samRecord.setReadName(readName);
    let samFlag = alignment.samFlag;
    samRecord.setFlags(samFlag);
    if alignment.refId >= 0 {
        samRecord
            .setReferenceName(reference(refNames, alignment.refId)?)
            .map_err(sam_error)?;
    } else if alignment.mateRefId >= 0 {
        samRecord
            .setReferenceName(reference(refNames, alignment.mateRefId)?)
            .map_err(sam_error)?;
    }
    if alignment.refStart >= 0 {
        samRecord.setAlignmentStart(alignment.refStart.wrapping_add(1))
    } else if alignment.mateRefStart >= 0 {
        samRecord.setAlignmentStart(alignment.mateRefStart.wrapping_add(1))
    }
    if alignment.mapQual >= 0 {
        samRecord.setMappingQuality(alignment.mapQual)
    }
    let reverse = SAMFlag::READ_REVERSE_STRAND.isSet(samFlag)
        && SAMFlag::SECONDARY_ALIGNMENT.isUnset(samFlag);
    let mut bases = std::borrow::Cow::Borrowed(basesArg);
    let mut quals = std::borrow::Cow::Borrowed(qualsArg.unwrap_or_default());
    if reverse {
        bases = std::borrow::Cow::Owned(simpleReverseComplement(basesArg));
        quals.to_mut().reverse();
    }
    if let Some(text) = alignment.cigar.filter(|s| !s.is_empty()) {
        let mut cigar = TextCigarCodec::decode(text).map_err(invalid)?;
        if !softClipAlts && SAMFlag::SUPPLEMENTARY_ALIGNMENT.isSet(samFlag) {
            let soft = |e: &CigarElement| e.getOperator() == CigarOperator::S;
            if cigar.getFirstCigarElement().is_some_and(soft)
                || cigar.getLastCigarElement().is_some_and(soft)
            {
                let mut tmpCigar = Cigar::new();
                for ele in cigar.getCigarElements() {
                    tmpCigar.add(if soft(ele) {
                        CigarElement::new(ele.getLength(), CigarOperator::H).map_err(invalid)?
                    } else {
                        *ele
                    });
                }
                cigar = tmpCigar;
            }
            bases =
                std::borrow::Cow::Owned(copyOfRange(&bases, alignment.seqStart, alignment.seqEnd)?);
            if !quals.is_empty() {
                quals = std::borrow::Cow::Owned(copyOfRange(
                    &quals,
                    alignment.seqStart,
                    alignment.seqEnd,
                )?)
            }
        }
        samRecord.setCigar(cigar);
        for (key, n) in [
            (b"NM", alignment.nMismatches),
            (b"AS", alignment.alignerScore),
            (b"XS", alignment.suboptimalScore),
        ] {
            setAttribute(&mut samRecord, key, Some(SAMTagValue::Integer(n)))?;
        }
        for (key, tag) in [(b"MD", alignment.mdTag), (b"XA", alignment.xaTag)] {
            // The fresh record cannot already contain a tag to remove.
            if let Some(value) = tag {
                setAttribute(
                    &mut samRecord,
                    key,
                    Some(SAMTagValue::String(value.to_owned())),
                )?;
            }
        }
    } else if alwaysGenerateASandXS {
        for key in [b"AS", b"XS"] {
            setAttribute(&mut samRecord, key, Some(SAMTagValue::Integer(0)))?;
        }
    }

    if SAMFlag::READ_PAIRED.isSet(samFlag) {
        if alignment.mateRefId >= 0 {
            samRecord
                .setMateReferenceName(reference(refNames, alignment.mateRefId)?)
                .map_err(sam_error)?;
        } else if alignment.refId >= 0 {
            samRecord
                .setMateReferenceName(reference(refNames, alignment.refId)?)
                .map_err(sam_error)?;
        }
        if alignment.mateRefStart >= 0 {
            samRecord.setMateAlignmentStart(alignment.mateRefStart.wrapping_add(1))
        } else if alignment.refStart >= 0 {
            samRecord.setMateAlignmentStart(alignment.refStart.wrapping_add(1))
        }
        if alignment.templateLen != 0 {
            samRecord.setInferredInsertSize(alignment.templateLen)
        }
    }
    // SAMRecord::new starts with NULL_SEQUENCE and NULL_QUALS.
    // Keep these buffers for secondary alignments and absent qualities.
    if SAMFlag::SECONDARY_ALIGNMENT.isUnset(samFlag) {
        if !bases.is_empty() {
            samRecord.setReadBases(bases.into_owned());
        }
        if !quals.is_empty() {
            samRecord.setBaseQualities(quals.into_owned());
        }
    }
    if let Some(rg) = readGroup {
        setAttribute(
            &mut samRecord,
            b"RG",
            Some(SAMTagValue::String(rg.to_owned())),
        )?;
    }
    Ok(samRecord)
}

/// Keys are positions in the source slice. BwaMemAlignment uses object
/// identity, so alignments with identical contents stay distinct.
pub fn createSATags(
    alignments: &[BwaMemAlignment],
    refNames: &[String],
) -> HtsResult<HashMap<usize, String>> {
    tagsForViews(alignments.iter().copied(), refNames)
}

fn tagsForViews<'a>(
    alignments: impl ExactSizeIterator<Item = BwaMemAlignment<'a>>,
    refNames: &[String],
) -> HtsResult<HashMap<usize, String>> {
    if alignments.len() < 2 {
        return Ok(HashMap::new());
    }
    let mut selfTags = Vec::with_capacity(alignments.len());
    let mut total = 0;
    for (idx, alignment) in alignments.enumerate() {
        if SAMFlag::SECONDARY_ALIGNMENT.isUnset(alignment.samFlag) {
            let tag = asTag(&alignment, refNames)?;
            total += tag.len();
            selfTags.push((idx, tag));
        }
    }
    let mut saTags = HashMap::with_capacity(selfTags.len());
    for (idx, own) in &selfTags {
        let mut saTag = String::with_capacity(total - own.len());
        for (idx2, tag) in &selfTags {
            if idx2 != idx {
                saTag.push_str(tag)
            }
        }
        saTags.insert(*idx, saTag);
    }
    Ok(saTags)
}
pub fn asTag(alignment: &BwaMemAlignment, refNames: &[String]) -> HtsResult<String> {
    let name = reference(refNames, alignment.refId)?;
    let start = alignment.refStart.wrapping_add(1);
    let strand = if SAMFlag::READ_REVERSE_STRAND.isSet(alignment.samFlag) {
        '-'
    } else {
        '+'
    };
    let cigar=alignment.cigar.ok_or_else(||exception("java.lang.NullPointerException",
        "Cannot invoke \"String.replace(char, char)\" because the return value of \"org.broadinstitute.hellbender.utils.bwa.BwaMemAlignment.getCigar()\" is null"))?;
    Ok(format!(
        "{name},{start},{strand},{},{},{};",
        cigar.replace('H', "S"),
        alignment.mapQual,
        alignment.nMismatches
    ))
}

pub fn toSAMStreamForRead<'a>(
    readName: &'a str,
    contigSequence: &'a [u8],
    alignments: &'a [BwaMemAlignment<'a>],
    header: &'a Arc<SAMFileHeader>,
    refNames: &'a [String],
    contigAlignmentsReadGroup: Option<&'a SAMReadGroupRecord>,
) -> HtsResult<impl Iterator<Item = HtsResult<SAMRecord>> + 'a> {
    recordsForViews(
        readName, contigSequence, alignments.iter().copied(), header, refNames,
        contigAlignmentsReadGroup,
    )
}

/// Borrow the original fields in both passes. The second pass creates each
/// SAM record only when requested, and can own a formatted name.
pub(crate) fn recordsForViews<'a>(
    readName: impl AsRef<str> + 'a,
    contigSequence: &'a [u8],
    alignments: impl ExactSizeIterator<Item = BwaMemAlignment<'a>> + Clone + 'a,
    header: &'a Arc<SAMFileHeader>,
    refNames: &'a [String],
    contigAlignmentsReadGroup: Option<&'a SAMReadGroupRecord>,
) -> HtsResult<impl Iterator<Item = HtsResult<SAMRecord>> + 'a> {
    let mut saTagMap = tagsForViews(alignments.clone(), refNames)?;
    Ok(alignments.enumerate().map(move |(idx, a)| {
        let mut record = applyAlignment(
            readName.as_ref(),
            contigSequence,
            None,
            None,
            &a,
            refNames,
            header,
            false,
            false,
        )?;
        if let Some(tag) = saTagMap.remove(&idx) {
            setAttribute(&mut record, b"SA", Some(SAMTagValue::String(tag)))?;
        }
        if let Some(group) = contigAlignmentsReadGroup {
            setAttribute(
                &mut record,
                b"RG",
                group.getId().map(|s| SAMTagValue::String(s.to_owned())),
            )?;
        }
        Ok(record)
    }))
}
