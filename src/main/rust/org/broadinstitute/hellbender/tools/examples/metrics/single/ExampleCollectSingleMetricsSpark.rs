use super::single_args::ExampleSingleMetricsArgumentCollection;
use super::single_spark::ExampleSingleMetricsCollectorSpark;
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool, metrics_collector_spark_tool};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
pub(super) const NAME: &str = "ExampleCollectSingleMetricsSpark";
pub(super) fn runTool(ctx: GATKSparkTool<'_>, args: &ParsedArguments<'_>) -> HtsResult<()> {
    let input = ExampleSingleMetricsArgumentCollection::new(args)?;
    metrics_collector_spark_tool::runTool::<ExampleSingleMetricsCollectorSpark>(
        NAME,
        ctx,
        args,
        input,
        None,
        &[("output", None)],
    )
}
