#![allow(non_snake_case)]
use super::PairedEnds;
use crate::{
    failure::HtsResult,
    mark_duplicates_scoring_strategy::MarkDuplicatesScoringStrategy,
    reads_key::{getKeyForFragment, KeyForFragment, ReadEnd},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) struct Fragment<'a> {
    pub(crate) key: KeyForFragment,
    pub(crate) ends: PairedEnds<'a>,
}
impl<'a> Fragment<'a> {
    pub(crate) fn new(
        name: &'a str,
        partitionIndex: u32,
        read: &SAMRecord,
        end: ReadEnd,
        strategy: MarkDuplicatesScoringStrategy,
    ) -> HtsResult<Self> {
        let key = getKeyForFragment(
            end.start,
            end.reverse,
            i32::from(end.index as i16),
            end.library,
        );
        let ends = PairedEnds::new(name, partitionIndex, strategy.score(read)?, end.reverse);
        Ok(Self { key, ends })
    }
}
