use super::multi_row::ExampleMultiMetrics;
use crate::{
    failure::HtsResult, multi_level_metrics::MultiLevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
pub(super) struct PerUnitExampleMultiMetricsCollector(ExampleMultiMetrics);
impl PerUnitExampleMultiMetricsCollector {
    pub(super) fn new(level: MultiLevelMetrics) -> Self {
        Self(ExampleMultiMetrics::new(level))
    }
}
impl PerUnitMetricCollector for PerUnitExampleMultiMetricsCollector {
    // PerUnitExampleMultiMetricsCollectorArgs carries no per-read fields.
    type Args<'r> = super::unit_args::PerUnitExampleMultiMetricsCollectorArgs;
    type Key = i32;
    fn acceptRecord(&mut self, _: &Self::Args<'_>) {
        self.0.addRead();
    }
    fn addMetricsToFile(self, file: &mut MetricsFile<Self::Key>) -> HtsResult<()> {
        file.addMetric(self.0.finish());
        Ok(())
    }
}
