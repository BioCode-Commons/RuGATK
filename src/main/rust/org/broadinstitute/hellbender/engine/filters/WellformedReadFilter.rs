//! Default ReadWalker filter in GATK 4.7.0.0. Its constituents are specified
//! in WellformedReadFilter.createFilter() and ReadFilterLibrary.java.

use std::io;

use noodles_sam::{
    alignment::{
        record::{
            cigar::op::Kind,
            data::field::{Tag, Value},
        },
        Record,
    },
    Header,
};

pub(crate) fn test(record: &dyn Record, header: &Header, read_length: usize) -> io::Result<bool> {
    let start = record.alignment_start().transpose()?;
    let mapped = !record.flags()?.is_unmapped()
        && start.is_some()
        && record.reference_sequence_id(header).is_some();
    if mapped {
        let reference = match record.reference_sequence(header) {
            Some(Ok((_, reference))) => reference,
            None => return Ok(false),
            // AlignmentAgreesWithHeader rejects mapped SAM records on an unknown contig.
            Some(Err(err)) if err.kind() == io::ErrorKind::InvalidData => return Ok(false),
            Some(Err(err)) => return Err(err),
        };
        if start.is_some_and(|s| usize::from(s) > reference.length().get()) {
            return Ok(false);
        }
    }

    match record.data().get(&Tag::READ_GROUP).transpose()? {
        None => return Ok(false),
        Some(Value::String(_)) => {}
        Some(_) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "non-string RG tag",
            ))
        }
    }
    if read_length == 0 || read_length != record.quality_scores().len() {
        return Ok(false);
    }

    let mut cigar_read_length = 0i32;
    let mut alignment_span = 0i32;
    for result in record.cigar().iter() {
        let op = result?;
        if op.kind() == Kind::Skip {
            return Ok(false);
        }
        if op.kind().consumes_read() {
            cigar_read_length = cigar_read_length.wrapping_add(op.len() as i32);
        }
        if op.kind().consumes_reference() {
            alignment_span = alignment_span.wrapping_add(op.len() as i32);
        }
    }
    // GATK evaluates end - start + 1 using Java int arithmetic.
    Ok(!mapped || (alignment_span >= 0 && cigar_read_length as usize == read_length))
}
