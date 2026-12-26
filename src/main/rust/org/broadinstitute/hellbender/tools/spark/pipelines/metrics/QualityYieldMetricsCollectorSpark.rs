#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metrics_collector_spark::MetricsCollectorSpark,
    metrics_utils::saveMetrics,
    quality_yield_metrics::QualityYieldMetrics,
    quality_yield_metrics_argument_collection::QualityYieldMetricsArgumentCollection,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricsFile, StringHeader},
    SAMFileHeader, SAMRecord,
};

pub(crate) struct QualityYieldMetricsCollectorSpark<'a> {
    args: QualityYieldMetricsArgumentCollection<'a>,
    metricsFile: MetricsFile<i32>,
    metrics: QualityYieldMetrics,
}

impl<'a> MetricsCollectorSpark for QualityYieldMetricsCollectorSpark<'a> {
    type Inputs = QualityYieldMetricsArgumentCollection<'a>;

    fn initialize(
        args: Self::Inputs,
        _header: &SAMFileHeader,
        defaultHeaders: &[String],
    ) -> HtsResult<Self> {
        let mut metricsFile = MetricsFile::<i32>::new();
        for header in defaultHeaders {
            metricsFile.addHeader(
                StringHeader::withValue(header.as_str()).map_err(|e| Failure(3, e.to_string()))?,
            );
        }
        let metrics =
            QualityYieldMetrics::default().setUseOriginalQualities(args.useOriginalQualities);
        Ok(Self {
            args,
            metricsFile,
            metrics,
        })
    }

    fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.metrics.addRead(read)
    }

    fn saveMetrics(mut self, _inputBaseName: &str) -> HtsResult<()> {
        self.metricsFile.addMetric(self.metrics.finish());
        saveMetrics(&self.metricsFile, self.args.base.output)
    }
}
