//! MateDistantReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) fn test(read: &ruhtsjdk::htsjdk::samtools::SAMRecord, distance: i32) -> bool {
    read.getAlignmentStart().wrapping_sub(read.getMateAlignmentStart()).wrapping_abs() >= distance
        || read.getReferenceName() != read.getMateReferenceName()
}
