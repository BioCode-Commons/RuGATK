#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::metrics::{MetricHistogramKey, MetricsFile};

pub(crate) trait PerUnitMetricCollector {
    type Args;
    type Key: MetricHistogramKey;
    fn acceptRecord(&mut self, args: &Self::Args);
    fn finish(&mut self) {}
    fn addMetricsToFile(self, file: &mut MetricsFile<Self::Key>) -> HtsResult<()>;
}
