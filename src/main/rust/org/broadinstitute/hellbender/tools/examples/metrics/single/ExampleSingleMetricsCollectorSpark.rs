use super::single_row::ExampleSingleMetrics;
use crate::{
    failure::HtsResult, metrics_collector_spark::MetricsCollectorSpark, metrics_utils::saveMetrics,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMFileHeader, SAMRecord};
pub(super) struct ExampleSingleMetricsCollectorSpark<'a> {
    output: &'a str,
    file: MetricsFile<i32>,
    metrics: ExampleSingleMetrics,
}
impl<'a> MetricsCollectorSpark for ExampleSingleMetricsCollectorSpark<'a> {
    type Inputs = super::single_args::ExampleSingleMetricsArgumentCollection<'a>;
    fn initialize(args: Self::Inputs, _: &SAMFileHeader, headers: &[String]) -> HtsResult<Self> {
        Ok(Self {
            output: args.output,
            file: super::metricsFile(headers)?,
            metrics: ExampleSingleMetrics::default(),
        })
    }
    fn acceptRecord(&mut self, _: &SAMRecord) -> HtsResult<()> {
        self.metrics.addRead();
        Ok(())
    }
    fn saveMetrics(mut self, _: &str) -> HtsResult<()> {
        self.file.addMetric(self.metrics.finish());
        saveMetrics(&self.file, self.output)
    }
}
