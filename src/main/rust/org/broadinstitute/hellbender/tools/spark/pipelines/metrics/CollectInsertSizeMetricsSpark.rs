#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_spark_tool::GATKSparkTool,
    insert_size_metrics_argument_collection::InsertSizeMetricsArgumentCollection,
    insert_size_metrics_collector_spark::InsertSizeMetricsCollectorSpark,
    metrics_collector_spark_tool,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn getInputArguments<'a>(
    args: &'a ParsedArguments,
) -> HtsResult<InsertSizeMetricsArgumentCollection<'a>> {
    InsertSizeMetricsArgumentCollection::new(args)
}

pub(crate) fn runTool(
    mut ctx: GATKSparkTool,
    args: &ParsedArguments,
    inputArgs: InsertSizeMetricsArgumentCollection,
    limit: Option<u64>,
) -> HtsResult<()> {
    crate::read_walker_native::Filter::combineInsertSizeFilters(&mut ctx.filters);
    metrics_collector_spark_tool::runTool::<InsertSizeMetricsCollectorSpark>(
        "CollectInsertSizeMetricsSpark",
        ctx,
        args,
        inputArgs,
        limit,
        &[
            ("histogram-plot-file", None),
            ("histogram-plot-deviations-tolerance", Some("10.0")),
            ("width", None),
            ("min-category-reads-percentage", Some("0.05")),
            ("produce-plot", Some("false")),
            ("metric-accumulation-level", Some("ALL_READS")),
            ("output", None),
        ],
    )
}
