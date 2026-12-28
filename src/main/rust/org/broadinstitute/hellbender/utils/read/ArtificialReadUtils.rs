//! The CIGAR-only view used by SplitNCigarReads for a mate's MC tag.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMFileHeader, SAMRecord};
use std::ops::Range;

pub(crate) struct MateSection {
    pub(crate) elements: Range<usize>,
    pub(crate) bases: Range<i32>,
}

pub(crate) struct MateRead {
    pub(crate) cigar: Cigar,
    pub(crate) readLength: i32,
    pub(crate) firstSection: Option<MateSection>,
}

/// Projection of createArtificialRead(header, cigar). Its only production
/// consumer reads the mate's CIGAR and length. The mate is unpaired and has
/// no MC of its own, so no bases, qualities or SAM record are needed.
pub(crate) fn createArtificialRead(
    header: Option<&SAMFileHeader>,
    cigar: Cigar,
) -> HtsResult<MateRead> {
    let mut readLength = 0i32;
    let mut firstSection = None;
    let mut firstElement = 0;
    let mut firstBase = 0;
    let mut hasAlignment = false;
    for (index, element) in cigar.getCigarElements().iter().enumerate() {
        let op = element.getOperator();
        if op.consumesReadBases() {
            readLength = readLength.wrapping_add(element.getLength());
        }
        // Cache the two coordinates while computing Cigar.getReadLength.
        // Only a run ending at N can initiate the split. S/H/P alone do not.
        if firstSection.is_none() {
            if op == CigarOperator::N {
                if hasAlignment {
                    firstSection = Some(MateSection {
                        elements: firstElement..index,
                        bases: firstBase..readLength,
                    });
                } else {
                    firstElement = index + 1;
                    firstBase = readLength;
                }
            } else if op.isAlignment() || op.isIndel() {
                hasAlignment = true;
            }
        }
    }
    // createArtificialSAMRecord allocates length bytes before resolving
    // reference index zero. Retain that validation order without allocating.
    if readLength < 0 {
        return Err(exception("java.lang.NegativeArraySizeException", readLength));
    }
    SAMRecord::resolveNameFromIndex(0, header).map_err(sam_error)?;
    Ok(MateRead { cigar, readLength, firstSection })
}
