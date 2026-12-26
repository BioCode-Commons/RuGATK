//! CountReadsSpark overrides GATKSparkTool's well-formed filter.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool};

pub(crate) const DEFAULT_READ_FILTERS: &[&str] = &["AllowAllReadsReadFilter"];

pub(crate) fn runTool(ctx: GATKSparkTool) -> HtsResult<i64> {
    let reads = ctx.reads.ok_or("Missing reads")?;
    reads.getParallelReads(ctx.filters, ctx.intervals.as_deref(), ctx.unmapped, |_| {
        Ok(1)
    })
}
