//! STR loci retain the signed Java field widths on disk.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};
#[derive(Clone, Copy)]
pub(crate) struct DragstrLocus {
    pub(crate) chromosomeIndex: i32,
    pub(crate) start: i64,
    pub(crate) period: u8,
    pub(crate) length: i16,
    pub(crate) mask: i64,
}
impl DragstrLocus {
    pub(crate) fn make(
        chromosomeIndex: i32,
        start: i64,
        period: u8,
        length: i16,
        mask: i64,
    ) -> HtsResult<Self> {
        if chromosomeIndex < 0 || start <= 0 || period == 0 || length <= 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "invalid STR locus",
            ));
        }
        Ok(Self {
            chromosomeIndex,
            start,
            period,
            length,
            mask,
        })
    }
    pub(crate) fn getEnd(&self) -> i64 {
        self.start + i64::from(self.length) - 1
    }
    pub(crate) fn getRepeats(&self) -> usize {
        self.length as usize / self.period as usize
    }
}
