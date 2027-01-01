use super::multi_args::ExampleMultiMetricsArgumentCollection;
use super::multi_spark::ExampleMultiMetricsCollectorSpark;
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool, metrics_collector_spark_tool};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
pub(super) const NAME: &str = "ExampleCollectMultiMetricsSpark";
pub(super) fn runTool(ctx: GATKSparkTool<'_>, args: &ParsedArguments<'_>) -> HtsResult<()> {
    let input = ExampleMultiMetricsArgumentCollection::new(args)?;
    metrics_collector_spark_tool::runTool::<ExampleMultiMetricsCollectorSpark>(
        NAME,
        ctx,
        args,
        input,
        None,
        &[
            ("metric-accumulation-level", Some("ALL_READS")),
            ("output", None),
        ],
    )
}
