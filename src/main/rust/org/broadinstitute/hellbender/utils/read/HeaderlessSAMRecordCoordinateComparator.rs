//! Coordinate ordering without consulting a record's attached header.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMRecordQueryNameComparator};
use std::cmp::Ordering;

pub(crate) struct HeaderlessSAMRecordCoordinateComparator<'a> {
    pub(crate) header: &'a SAMFileHeader,
}

impl HeaderlessSAMRecordCoordinateComparator<'_> {
    pub(crate) fn compareCoordinates(&self, left: &SAMRecord, right: &SAMRecord) -> Ordering {
        match (
            self.header.getSequenceIndex(left.getReferenceName()),
            self.header.getSequenceIndex(right.getReferenceName()),
        ) {
            (-1, -1) => Ordering::Equal,
            (-1, _) => Ordering::Greater,
            (_, -1) => Ordering::Less,
            (a, b) => a
                .cmp(&b)
                .then_with(|| left.getAlignmentStart().cmp(&right.getAlignmentStart())),
        }
    }
    pub(crate) fn compare(&self, left: &SAMRecord, right: &SAMRecord) -> Ordering {
        self.compareCoordinates(left, right)
            .then_with(|| {
                left.getReadNegativeStrandFlag()
                    .cmp(&right.getReadNegativeStrandFlag())
            })
            .then_with(|| {
                SAMRecordQueryNameComparator::compareReadNames(
                    left.getReadName().unwrap_or(""),
                    right.getReadName().unwrap_or(""),
                )
                .cmp(&0)
            })
            .then_with(|| left.getFlags().cmp(&right.getFlags()))
            .then_with(|| left.getMappingQuality().cmp(&right.getMappingQuality()))
            .then_with(|| {
                self.header
                    .getSequenceIndex(left.getMateReferenceName())
                    .cmp(&self.header.getSequenceIndex(right.getMateReferenceName()))
            })
            .then_with(|| {
                left.getMateAlignmentStart()
                    .cmp(&right.getMateAlignmentStart())
            })
            .then_with(|| {
                left.getInferredInsertSize()
                    .cmp(&right.getInferredInsertSize())
            })
    }
}
