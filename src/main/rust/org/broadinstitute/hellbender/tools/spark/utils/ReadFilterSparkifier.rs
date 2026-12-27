//! Bind a filter (including its header and counters) once for a partition.
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct ReadFilterSparkifier<F> {
    filter: F,
}
impl<F: FnMut(&SAMRecord) -> HtsResult<bool>> ReadFilterSparkifier<F> {
    pub fn new(filter: F) -> Self {
        Self { filter }
    }
    pub fn call(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        (self.filter)(read)
    }
}
