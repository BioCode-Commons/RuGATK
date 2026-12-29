//! SoftClippedReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) fn test(cigar: &ruhtsjdk::htsjdk::samtools::Cigar, maximum: f64, ends_only: bool) -> bool {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let elements = cigar.getCigarElements();
    if ends_only && elements.is_empty() { return true; }
    // The Java denominator includes every CIGAR operation, even H, D and N.
    let mut total = 0i32;
    let mut clipped = 0i32;
    for (index, element) in elements.iter().enumerate() {
        let length = element.getLength();
        if element.getOperator() == CigarOperator::S
            && (!ends_only || index == 0 || index + 1 == elements.len()) {
            clipped = clipped.wrapping_add(length);
        }
        total = total.wrapping_add(length);
    }
    let ratio = if total == 0 { 0.0 } else { f64::from(clipped) / f64::from(total) };
    ratio <= maximum
}
