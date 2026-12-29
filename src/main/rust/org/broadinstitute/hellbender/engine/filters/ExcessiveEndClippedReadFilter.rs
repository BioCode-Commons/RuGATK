//! ExcessiveEndClippedReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) fn test(cigar: &ruhtsjdk::htsjdk::samtools::Cigar, maximum: i32) -> bool {
    let elements = cigar.getCigarElements();
    let left = elements.iter().take_while(|e| e.getOperator().isClipping())
        .fold(0i32, |n, e| n.wrapping_add(e.getLength()));
    left <= maximum && elements.iter().rev().take_while(|e| e.getOperator().isClipping())
        .fold(0i32, |n, e| n.wrapping_add(e.getLength())) <= maximum
}
