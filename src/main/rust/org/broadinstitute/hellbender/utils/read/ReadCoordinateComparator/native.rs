//! GATKRead ordering on native SAM records. GATK reconstructs SAM flags
//! and omits mate comparisons for unpaired reads.
#![allow(non_snake_case)]
use crate::{
    headerless_sam_record_coordinate_comparator::HeaderlessSAMRecordCoordinateComparator,
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMRecordQueryNameComparator};
use std::cmp::Ordering;

pub(crate) struct ReadCoordinateComparator<'a> {
    pub(crate) header: &'a SAMFileHeader,
}

fn mateIsUnmapped(read: &SAMRecord) -> bool {
    read.getFlags() & 8 != 0
        || read.getMateReferenceName() == "*"
        || read.getMateAlignmentStart() == 0
}

fn getSAMFlagsForRead(read: &SAMRecord) -> i32 {
    let mut flags = read.getFlags() & 0xfff;
    if !mapped(read) {
        flags = (flags | 4) & !16;
    }
    if !read.getReadPairedFlag() {
        flags &= !(2 | 8 | 32 | 64 | 128);
    } else if mateIsUnmapped(read) {
        flags = (flags | 8) & !32;
    }
    flags
}

impl ReadCoordinateComparator<'_> {
    fn matePosition(&self, read: &SAMRecord) -> (i32, i32) {
        if mateIsUnmapped(read) {
            (-1, 0)
        } else {
            (
                self.header.getSequenceIndex(read.getMateReferenceName()),
                read.getMateAlignmentStart(),
            )
        }
    }
    pub(crate) fn compare(&self, first: &SAMRecord, second: &SAMRecord) -> Ordering {
        HeaderlessSAMRecordCoordinateComparator {
            header: self.header,
        }
        .compareCoordinates(first, second)
        .then_with(|| {
            first
                .getReadNegativeStrandFlag()
                .cmp(&second.getReadNegativeStrandFlag())
        })
        .then_with(|| match (first.getReadName(), second.getReadName()) {
            (Some(a), Some(b)) => SAMRecordQueryNameComparator::compareReadNames(a, b).cmp(&0),
            _ => Ordering::Equal,
        })
        .then_with(|| getSAMFlagsForRead(first).cmp(&getSAMFlagsForRead(second)))
        .then_with(|| first.getMappingQuality().cmp(&second.getMappingQuality()))
        .then_with(|| {
            if first.getReadPairedFlag() && second.getReadPairedFlag() {
                self.matePosition(first).cmp(&self.matePosition(second))
            } else {
                Ordering::Equal
            }
        })
        .then_with(|| {
            first
                .getInferredInsertSize()
                .cmp(&second.getInferredInsertSize())
        })
    }
}
