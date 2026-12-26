//! FlagStatSpark's long counters are additive. A local, ordered decoder can
//! add directly to one accumulator without building and merging partials.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    flag_stat_native::{apply, FlagStatus},
    gatk_spark_tool::GATKSparkTool,
};

pub(crate) fn runTool(ctx: GATKSparkTool) -> HtsResult<String> {
    let reads = ctx.reads.ok_or("Missing reads")?;
    let mut result = FlagStatus::default();
    reads.forEachRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| apply(&mut result, read),
    )?;
    Ok(result.toString())
}
