//! Counted entries of CompressedDataList used by allele-specific histograms.
//! Java sorts keys before reporting or computing a median. Keep them ordered
//! here so neither operation needs to allocate another key set.
#![allow(non_snake_case)]

use std::collections::BTreeMap;

#[derive(Clone)]
pub(crate) struct CompressedDataList<T> {
    valueCounts: BTreeMap<T, i32>,
}

impl<T> Default for CompressedDataList<T> {
    fn default() -> Self {
        Self {
            valueCounts: BTreeMap::new(),
        }
    }
}

impl<T: Ord> CompressedDataList<T> {
    pub(crate) fn getValueCounts(&self) -> &BTreeMap<T, i32> {
        &self.valueCounts
    }

    pub(crate) fn isEmpty(&self) -> bool {
        self.valueCounts.is_empty()
    }

    pub(crate) fn add(&mut self, val: T, count: i32) {
        let current = self.valueCounts.entry(val).or_default();
        *current = current.wrapping_add(count);
    }
}
