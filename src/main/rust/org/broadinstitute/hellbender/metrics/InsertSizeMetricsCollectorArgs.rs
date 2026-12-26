#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::PairOrientation;

pub(crate) struct InsertSizeMetricsCollectorArgs {
    insertSize: i32,
    po: PairOrientation,
}

impl InsertSizeMetricsCollectorArgs {
    pub(crate) fn new(insertSize: i32, po: PairOrientation) -> Self {
        Self { insertSize, po }
    }
    pub(crate) fn getInsertSize(&self) -> i32 {
        self.insertSize
    }
    pub(crate) fn getPairOrientation(&self) -> PairOrientation {
        self.po
    }
}
