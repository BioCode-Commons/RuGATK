//! Inclusive, dictionary-ordered intervals for Rust variant walkers.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval, variant_walker::native::user};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub(crate) fn createSetFromSequenceDictionary(
    dict: &SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    dict.getSequences()
        .iter()
        .map(|s| {
            let name = s
                .getSequenceName()
                .ok_or_else(|| user("Missing sequence name"))?;
            SimpleInterval::new(Some(name), 1, s.getSequenceLength()).map_err(user)
        })
        .collect()
}

// Both lists have already been sorted and merged. An exclusion spanning
// multiple included ranges must be revisited until its end has passed.
pub(crate) fn subtractRegions(
    included: Vec<SimpleInterval>,
    excluded: &[SimpleInterval],
    dict: &SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    let mut remaining = Vec::with_capacity(included.len());
    let mut i = 0;
    for interval in included {
        let name = interval.getContig();
        let rank = dict.getSequenceIndex(name);
        let mut begin = Some(interval.getStart());
        let end = interval.getEnd();
        while let (Some(start), Some(cut)) = (begin, excluded.get(i)) {
            let other = dict.getSequenceIndex(cut.getContig());
            if other < rank || (other == rank && cut.getEnd() < start) {
                i += 1;
                continue;
            }
            if other > rank || cut.getStart() > end {
                break;
            }
            if cut.getStart() > start {
                remaining.push(
                    SimpleInterval::new(Some(name), start, cut.getStart() - 1).map_err(user)?,
                );
            }
            if cut.getEnd() >= end {
                begin = None;
                break;
            }
            begin = Some(cut.getEnd() + 1);
            i += 1;
        }
        if let Some(start) = begin {
            remaining.push(SimpleInterval::new(Some(name), start, end).map_err(user)?);
        }
    }
    Ok(remaining)
}
