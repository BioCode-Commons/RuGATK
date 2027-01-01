//! PrintReadsSpark retains the order of the input records.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool, reads_spark_sink::ReadsSparkSink};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: crate::reads_spark_sink::WriteArguments,
) -> HtsResult<()> {
    let header = ctx.reads.as_ref().ok_or("Missing reads")?.sharedHeader();
    ReadsSparkSink::writeReads(ctx, args, header, false, settings.withBamPartitions())
}
