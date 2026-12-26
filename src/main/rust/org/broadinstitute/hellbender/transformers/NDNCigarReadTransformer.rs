//! NDNCigarReadTransformer.java
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::{exception, sam_error}};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarElement, CigarOperator as Op, SAMRecord};

pub(crate) fn apply(read: &mut SAMRecord) -> HtsResult<()> {
    let cigar = read.getCigar().map_err(sam_error)?;
    if cigar.isValid(read.getReadName(), -1).is_some() {
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "try to transform a read with non-valid cigar string: readName: {} Cigar String: {cigar}",
            read.getReadName().unwrap_or("null")
        )));
    }
    let updated = refactorNDNtoN(cigar)?;
    read.setCigar(updated);
    Ok(())
}

fn refactorNDNtoN(original: &Cigar) -> HtsResult<Cigar> {
    let mut elements = original.getCigarElements();
    let mut result = Cigar::new();
    while let Some(&first) = elements.first() {
        if elements.len() >= 3 && first.getOperator() == Op::N
            && elements[1].getOperator() == Op::D && elements[2].getOperator() == Op::N
        {
            let length = first.getLength().wrapping_add(elements[1].getLength())
                .wrapping_add(elements[2].getLength());
            result.add(CigarElement::new(length, Op::N)
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?);
            elements = &elements[3..];
        } else {
            result.add(first);
            elements = &elements[1..];
        }
    }
    Ok(result)
}
