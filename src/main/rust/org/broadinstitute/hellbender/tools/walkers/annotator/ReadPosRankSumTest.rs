//! Read distance used by ReadPosRankSumTest and ReadPosition.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    per_allele_annotation::{Read, Variant},
    read_utils::{getReadIndexForReferenceCoordinateInCigar, getSoftStart},
};

#[cfg(feature = "htsjdk-jni")]
pub fn getReadPosition(read: &Read, vc: &Variant) -> Option<f64> {
    let cigar = read.cigar;
    if read.start == vc.end.wrapping_add(1)
        && cigar
            .iter()
            .find(|e| !matches!(e.operator, b'H' | b'S'))
            .is_some_and(|e| e.operator == b'I')
    {
        return Some(0.0);
    }
    let (index, _) = getReadIndexForReferenceCoordinateInCigar(
        getSoftStart(read.start, cigar),
        cigar,
        vc.start,
    )?;
    let leading = cigar.first()?;
    let trailing = cigar.last()?;
    let left = index.wrapping_add(if leading.operator == b'H' {
        leading.length
    } else {
        0
    });
    let right = read
        .length
        .wrapping_sub(1)
        .wrapping_sub(index)
        .wrapping_add(if trailing.operator == b'H' {
            trailing.length
        } else {
            0
        });
    Some(f64::from(left.min(right)))
}

#[cfg(feature = "htsjdk-jni")]
pub fn isUsableRead(read: &Read, vc: &Variant) -> bool {
    crate::per_allele_annotation::isUsableRead(read)
        && getSoftStart(read.start, read.cigar) <= vc.end.wrapping_add(1)
        && crate::read_utils::getSoftEnd(read.end, read.cigar) >= vc.start
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub mod native {
    use crate::{
        failure::HtsResult,
        queryname_sam::sam_error,
        read_utils_native::{getReadIndexForReferenceCoordinate, getSoftEnd, getSoftStart},
    };
    use ruhtsjdk::htsjdk::{
        samtools::{CigarOperator as Op, SAMRecord},
        variant::variantcontext::VariantContext,
    };

    pub fn isUsableRead(read: &SAMRecord, vc: &VariantContext) -> HtsResult<bool> {
        Ok(!matches!(read.getMappingQuality(), 0 | 255)
            && getSoftStart(read)? <= vc.getEnd().wrapping_add(1)
            && getSoftEnd(read)? >= vc.getStart())
    }

    pub fn getReadPosition(read: &SAMRecord, vc: &VariantContext) -> HtsResult<Option<f64>> {
        let cigar = read.getCigar().map_err(sam_error)?;
        let elements = cigar.getCigarElements();
        if read.getAlignmentStart() == vc.getEnd().wrapping_add(1)
            && elements
                .iter()
                .map(|e| e.getOperator())
                .find(|op| !op.isClipping())
                == Some(Op::I)
        {
            return Ok(Some(0.0));
        }
        let Some((index, _)) =
            getReadIndexForReferenceCoordinate(getSoftStart(read)?, cigar, vc.getStart())
        else {
            return Ok(None);
        };
        // Unlike base quality, a hit in a deletion uses the next base's
        // offset. The original read also includes terminal hard clips.
        let leading = elements
            .first()
            .filter(|e| e.getOperator() == Op::H)
            .map_or(0, |e| e.getLength());
        let trailing = elements
            .last()
            .filter(|e| e.getOperator() == Op::H)
            .map_or(0, |e| e.getLength());
        let left = leading.wrapping_add(index);
        let right = read
            .getReadLength()
            .wrapping_sub(1)
            .wrapping_sub(index)
            .wrapping_add(trailing);
        Ok(Some(f64::from(left.min(right))))
    }
}
