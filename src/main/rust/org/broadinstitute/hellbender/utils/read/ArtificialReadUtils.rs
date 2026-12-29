//! Metadata view of the SAM mate CIGAR (MC) tag.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMFileHeader, SAMRecord};
use std::ops::Range;

pub struct MateSection {
    pub elements: Range<usize>,
    pub bases: Range<i32>,
}

pub struct MateRead {
    pub cigar: Cigar,
    pub readLength: i32,
    pub firstSection: Option<MateSection>,
}

/// Project the metadata of createArtificialRead(header, cigar) without
/// allocating a SAM record, bases or qualities. The stored ranges refer
/// to the original CIGAR elements and read offsets.
pub fn createArtificialRead(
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
