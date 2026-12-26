//! Lifecycle of one local Spark metrics collector.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SortOrder};

pub(crate) trait MetricsCollectorSpark: Sized {
    type Inputs;
    fn getExpectedSortOrder() -> SortOrder {
        SortOrder::coordinate
    }
    fn initialize(
        args: Self::Inputs,
        header: &SAMFileHeader,
        defaultHeaders: &[String],
    ) -> HtsResult<Self>;
    fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()>;
    fn collectMetrics(&mut self, ctx: GATKSparkTool<'_>) -> HtsResult<()> {
        let reads = ctx.reads.ok_or("Missing reads")?;
        reads.forEachRead(
            ctx.filters,
            ctx.intervals.as_deref(),
            ctx.unmapped,
            |read| self.acceptRecord(read),
        )
    }
    fn saveMetrics(self, inputBaseName: &str) -> HtsResult<()>;
}
