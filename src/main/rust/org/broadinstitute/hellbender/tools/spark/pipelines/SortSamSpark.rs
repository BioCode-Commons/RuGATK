//! SortSamSpark supports coordinate or query-name ordering.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    reads_spark_sink::ReadsSparkSink,
};
use ruhtsjdk::htsjdk::samtools::SortOrder;
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &["AllowAllReadsReadFilter"]
}

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: crate::reads_spark_sink::WriteArguments,
) -> HtsResult<()> {
    let order = match args.get("sort-order").unwrap_or("coordinate") {
        "coordinate" => SortOrder::coordinate,
        "queryname" => SortOrder::queryname,
        raw => return Err(Failure(1,format!("Argument sort-order has a bad value: {raw}. '{raw}' is not a valid value for SparkSortOrder. Allowed values are Possible values: {{coordinate, queryname}} "))),
    };
    let reads = ctx.reads.as_ref().ok_or("Missing reads")?;
    let header = if reads.getHeader().getSortOrder() == order {
        reads.sharedHeader()
    } else {
        let mut copy = reads
            .getHeader()
            .tryClone()
            .map_err(|e| Failure(3, e.to_string()))?;
        copy.setSortOrder(order);
        std::sync::Arc::new(copy)
    };
    ReadsSparkSink::writeReads(ctx, args, header, true, settings.withBamPartitions())
}
