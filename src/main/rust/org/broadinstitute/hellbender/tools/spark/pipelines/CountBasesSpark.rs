//! CountBasesSpark maps each accepted read to its length and sums longs.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool, read_walker_native::getLength};

pub(crate) fn runTool(ctx: GATKSparkTool) -> HtsResult<i64> {
    let reads = ctx.reads.ok_or("Missing reads")?;
    reads.getParallelReads(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| getLength(read).map(i64::from),
    )
}
