//! Locatable formatting and contig-bound clipping from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::simple_interval::{IntervalError, Locatable, SimpleInterval};

pub fn locatableToString(interval: Option<&dyn Locatable>) -> Result<String, IntervalError> {
    let interval = interval.ok_or_else(IntervalError::null)?;
    Ok(format!(
        "{}:{}-{}",
        interval.getContig().unwrap_or("null"),
        interval.getStart(),
        interval.getEnd()
    ))
}

pub fn trimIntervalToContig(
    contig: Option<&str>,
    start: i32,
    stop: i32,
    contig_length: i32,
) -> Result<Option<SimpleInterval>, IntervalError> {
    let contig = contig.ok_or_else(IntervalError::null)?;
    if contig_length < 1 {
        return Err(IntervalError::invalid(format!(
            "contigLength should be at least 1 but was {contig_length}"
        )));
    }
    let bounded_start = start.max(1);
    let bounded_stop = stop.min(contig_length);
    if bounded_start > contig_length || bounded_stop < 1 {
        Ok(None)
    } else {
        SimpleInterval::new(Some(contig), bounded_start, bounded_stop).map(Some)
    }
}
