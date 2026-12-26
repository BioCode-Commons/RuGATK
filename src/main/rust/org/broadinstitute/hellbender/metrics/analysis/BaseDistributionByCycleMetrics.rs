#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricField};

pub(crate) struct BaseDistributionByCycleMetrics {
    pub(crate) READ_END: i32,
    pub(crate) CYCLE: i32,
    pub(crate) PCT_A: f64,
    pub(crate) PCT_C: f64,
    pub(crate) PCT_G: f64,
    pub(crate) PCT_T: f64,
    pub(crate) PCT_N: f64,
}

impl From<BaseDistributionByCycleMetrics> for MetricBase {
    fn from(m: BaseDistributionByCycleMetrics) -> MetricBase {
        MetricBase::withFields(
            "org.broadinstitute.hellbender.metrics.analysis.BaseDistributionByCycleMetrics",
            [
                MetricField::new("READ_END", m.READ_END),
                MetricField::new("CYCLE", m.CYCLE),
                MetricField::new("PCT_A", m.PCT_A),
                MetricField::new("PCT_C", m.PCT_C),
                MetricField::new("PCT_G", m.PCT_G),
                MetricField::new("PCT_T", m.PCT_T),
                MetricField::new("PCT_N", m.PCT_N),
            ],
        )
    }
}
