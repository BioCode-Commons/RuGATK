//! The disabled logger accepts null sources and never triggers a count.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    ps_filter_logger::{PSFilterLogger, ReadCount},
};

#[derive(Default)]
pub struct PSFilterEmptyLogger;

impl PSFilterLogger for PSFilterEmptyLogger {
    fn logPrimaryReads(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn logReadsAfterPrealignedHostFilter(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn logReadsAfterQualityFilter(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn logReadsAfterHostFilter(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn logReadsAfterDeduplication(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn logFinalPairedReads(&mut self, _: ReadCount<'_>) -> HtsResult<()> {
        Ok(())
    }

    fn close(&mut self) -> HtsResult<()> {
        Ok(())
    }
}
