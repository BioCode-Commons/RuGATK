//! Read distance used by ReadPosRankSumTest and ReadPosition.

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
