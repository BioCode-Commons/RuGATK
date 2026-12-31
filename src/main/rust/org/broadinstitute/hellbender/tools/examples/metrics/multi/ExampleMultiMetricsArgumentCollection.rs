use crate::{
    failure::HtsResult,
    metric_accumulation_level_argument_collection::MetricAccumulationLevelArgumentCollection,
    metrics_argument_collection::MetricsArgumentCollection,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
pub(super) struct ExampleMultiMetricsArgumentCollection<'a> {
    pub(super) base: MetricsArgumentCollection<'a>,
    pub(super) level: MetricAccumulationLevelArgumentCollection,
}
impl<'a> ExampleMultiMetricsArgumentCollection<'a> {
    pub(super) fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            base: MetricsArgumentCollection::new(args)?,
            level: MetricAccumulationLevelArgumentCollection::new(args)?,
        })
    }
}
