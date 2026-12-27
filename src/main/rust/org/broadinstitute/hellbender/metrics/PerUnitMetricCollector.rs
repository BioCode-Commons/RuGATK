#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::metrics::{MetricHistogramKey, MetricsFile};

pub trait PerUnitMetricCollector {
    type Args<'r>;
    type Key: MetricHistogramKey;
    fn acceptRecord(&mut self, args: &Self::Args<'_>);
    fn finish(&mut self) {}
    fn addMetricsToFile(self, file: &mut MetricsFile<Self::Key>) -> HtsResult<()>;
}
