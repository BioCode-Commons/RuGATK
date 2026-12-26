#![allow(non_snake_case)]
use super::PairedEnds;
use crate::{
    failure::HtsResult,
    mark_duplicates_scoring_strategy::MarkDuplicatesScoringStrategy,
    reads_key::{getKeyForPair, KeyForPair, ReadEnd},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_core::picard::sam::markduplicates::util::read_ends::ReadEnds;

pub(crate) struct Pair<'a> {
    pub(crate) ends: PairedEnds<'a>,
    pub(crate) key: KeyForPair,
    read2Reverse: bool,
    wasFlipped: bool,
}
impl<'a> Pair<'a> {
    pub(crate) fn new(
        name: &'a str,
        partitionIndex: u32,
        a: (&SAMRecord, ReadEnd),
        b: (&SAMRecord, ReadEnd),
        strategy: MarkDuplicatesScoringStrategy,
        rg: i16,
    ) -> HtsResult<Self> {
        let score = strategy.score(a.0)?.wrapping_add(strategy.score(b.0)?);
        // For a tie on reference and unclipped position, prefer the
        // forward strand. Otherwise preserve the input order on ties.
        let order = |e: ReadEnd| (e.index, e.start, e.reverse);
        let (first, second) = if order(a.1) <= order(b.1) {
            (a, b)
        } else {
            (b, a)
        };
        let mut ends = PairedEnds::new(name, partitionIndex, score, first.1.reverse);
        ends.location.readGroupIndex = rg;
        Ok(Self {
            ends,
            key: getKeyForPair(first.1, second.1),
            read2Reverse: second.1.reverse,
            wasFlipped: second.0.getFlags() & 64 != 0,
        })
    }
    pub(crate) fn getOrientationForOpticalDuplicates(&self) -> i8 {
        let (r1, r2) = (self.ends.isRead1ReverseStrand(), self.read2Reverse);
        if self.wasFlipped {
            ReadEnds::getOrientationByte(r2, r1)
        } else {
            ReadEnds::getOrientationByte(r1, r2)
        }
    }
}
