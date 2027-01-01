#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_spark_tool::GATKSparkTool, metrics_collector_spark_tool,
    quality_yield_metrics_argument_collection::QualityYieldMetricsArgumentCollection,
    quality_yield_metrics_collector_spark::QualityYieldMetricsCollectorSpark,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &["AllowAllReadsReadFilter"]
}

pub(crate) fn runTool(ctx: GATKSparkTool, args: &ParsedArguments, limit: Option<u64>) -> HtsResult<()> {
    let inputArgs = QualityYieldMetricsArgumentCollection::new(args)?;
    metrics_collector_spark_tool::runTool::<QualityYieldMetricsCollectorSpark>(
        "CollectQualityYieldMetricsSpark",
        ctx,
        args,
        inputArgs,
        limit,
        &[("use-original-qualities", Some("true")), ("output", None)],
    )
}
