//! Counting leaves for the ordered AND list built by ReadFilter::fromList.
//! The walker owns the total and stops at the first failed delegate.
#![allow(non_snake_case)]
use super::{
    read_filter::{testDelegate, Element},
    Filter, HtsResult, SAMRecord, SAMSequenceDictionary,
};

pub(crate) struct CountingReadFilter<'a> {
    pub(super) name: &'a str,
    pub(super) filter: Filter<'a>,
    pub(super) inverted: bool,
    filteredCount: u64,
}

impl<'a> CountingReadFilter<'a> {
    pub(crate) fn new(name: &'a str, filter: Filter<'a>, inverted: bool) -> Self {
        Self { name, filter, inverted, filteredCount: 0 }
    }

    pub(super) fn addProjectedRejections(&mut self, count: u64) {
        self.filteredCount += count;
    }

    pub(super) fn getFilteredCount(&self) -> u64 {
        self.filteredCount
    }

    /// CountingAndReadFilter's simplified summary lists every leaf, including
    /// zero counts. Each rejected record contributes to precisely one leaf.
    pub(super) fn report(filters: &[Self], total: u64) {
        let mut rejected = 0u64;
        for leaf in filters {
            let count = leaf.getFilteredCount();
            rejected += count;
            eprintln!(
                "{count} read(s) filtered by: {}{} ",
                if leaf.inverted { "NOT " } else { "" },
                leaf.name,
            );
        }
        if filters.len() > 1 {
            eprintln!("{rejected} total reads filtered out of {total} reads processed");
        }
    }
}

impl Element for CountingReadFilter<'_> {
    fn setHeader(&mut self) -> HtsResult<()> {
        self.filter.set_header(self.inverted)
    }

    #[inline]
    fn test(&mut self, read: &SAMRecord, dictionary: &SAMSequenceDictionary) -> HtsResult<bool> {
        let passed = testDelegate(&self.filter, self.inverted, read, dictionary)?;
        if !passed {
            self.filteredCount += 1;
        }
        Ok(passed)
    }
}
