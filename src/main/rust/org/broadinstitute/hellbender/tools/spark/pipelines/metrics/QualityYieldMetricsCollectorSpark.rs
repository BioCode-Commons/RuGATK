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
    MetricQualityView, SAMFileHeader, SAMRecord,
};

pub(crate) struct QualityYieldMetricsCollectorSpark<'a> {
    args: QualityYieldMetricsArgumentCollection<'a>,
    metricsFile: MetricsFile<i32>,
    metrics: QualityYieldMetrics,
}

impl QualityYieldMetricsCollectorSpark<'_> {
    // Reopen and close the destination for every requested write, even
    // when the same immutable metrics and headers are written again.
    pub(crate) fn saveMetricsCopies(mut self, copies: usize) -> HtsResult<()> {
        self.metricsFile.addMetric(self.metrics.finish());
        for _ in 0..copies {
            saveMetrics(&self.metricsFile, self.args.base.output)?;
        }
        Ok(())
    }

    pub(crate) fn acceptQualityView(&mut self, view: MetricQualityView<'_>) -> HtsResult<()> {
        match view {
            MetricQualityView::Full(read) => self.acceptRecord(read),
            MetricQualityView::Packed { flags, qualities, .. } => {
                self.metrics.addPackedRead(flags, qualities);
                Ok(())
            }
        }
    }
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

    fn collectMetrics(
        &mut self,
        ctx: crate::gatk_spark_tool::GATKSparkTool<'_>,
        _results: Option<&mut crate::metrics_collector_spark::TaskResults>,
    ) -> HtsResult<()> {
        // Quality results have fixed size per partition, checked after traversal.
        let reads = ctx.reads.ok_or("Missing reads")?;
        reads.forEachQuality(ctx.filters, ctx.intervals.as_deref(), ctx.unmapped, |view| {
            self.acceptQualityView(view)
        })
    }

    fn saveMetrics(self, _inputBaseName: &str) -> HtsResult<()> {
        self.saveMetricsCopies(1)
    }
}
