//! OverclippedReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) fn test(cigar: &ruhtsjdk::htsjdk::samtools::Cigar, minimum: i32, single: bool) -> bool {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let mut aligned = 0i32;
    let mut blocks = 0i32;
    let mut previous_soft = false;
    for element in cigar.getCigarElements() {
        let op = element.getOperator();
        if op == CigarOperator::S {
            if !previous_soft { blocks = blocks.wrapping_add(1); }
        } else if op.consumesReadBases() {
            aligned = aligned.wrapping_add(element.getLength());
        }
        previous_soft = op == CigarOperator::S;
    }
    aligned >= minimum || blocks < if single { 1 } else { 2 }
}
