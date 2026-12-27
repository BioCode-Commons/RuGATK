#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricField};

pub(crate) struct AlleleFrequencyQCMetric {
    pub(crate) SAMPLE: String,
    pub(crate) METRIC_TYPE: String,
    pub(crate) METRIC_VALUE: f64,
    pub(crate) CHI_SQ_VALUE: f64,
}

impl From<AlleleFrequencyQCMetric> for MetricBase {
    fn from(metric: AlleleFrequencyQCMetric) -> Self {
        Self::withFields(
            "org.broadinstitute.hellbender.metrics.analysis.AlleleFrequencyQCMetric",
            [
                MetricField::new("SAMPLE", metric.SAMPLE),
                MetricField::new("METRIC_TYPE", metric.METRIC_TYPE),
                MetricField::new("METRIC_VALUE", metric.METRIC_VALUE),
                MetricField::new("CHI_SQ_VALUE", metric.CHI_SQ_VALUE),
            ],
        )
    }
}
