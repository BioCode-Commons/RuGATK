//! Translation between one-based inclusive and half-open SV intervals.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, simple_interval::SimpleInterval, sv_call_record_utils::argument,
    sv_interval::SVInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub(crate) fn getContigIDFromName(
    name: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<i32> {
    let id = dictionary.getSequenceIndex(name);
    if id < 0 {
        return Err(argument(format!(
            "Contig {name} not in provided contig ID to name map"
        )));
    }
    Ok(id)
}
pub(crate) fn locatableToSVInterval(
    interval: &SimpleInterval,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<SVInterval> {
    SVInterval::new(
        getContigIDFromName(interval.getContig(), dictionary)?,
        interval.getStart(),
        interval.getEnd().wrapping_add(1),
    )
}
