//! Logging callbacks only. Counting is supplied by the caller.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

/// A missing source represents a null argument. A disabled logger never
/// requests the count, and a failed count preserves the caller's error.
pub type ReadCount<'a> = Option<&'a mut dyn FnMut() -> Result<i64, Failure>>;

pub trait PSFilterLogger {
    fn logPrimaryReads(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn logReadsAfterPrealignedHostFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn logReadsAfterQualityFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn logReadsAfterHostFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn logReadsAfterDeduplication(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn logFinalPairedReads(&mut self, reads: ReadCount<'_>) -> HtsResult<()>;
    fn close(&mut self) -> HtsResult<()>;
}
