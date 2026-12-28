//! Boxed long columns are initially null, even when the file is closed.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricColumn, MetricField, MetricSchema},
    util::{FormatType, FormatValue},
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PSScoreMetrics {
    pub MAPPED_READS: Option<i64>,
    pub UNMAPPED_READS: Option<i64>,
}

impl PSScoreMetrics {
    const CLASS: &'static str =
        "org.broadinstitute.hellbender.tools.spark.pathseq.loggers.PSScoreMetrics";

    pub fn schema() -> MetricSchema {
        MetricSchema::new(Self::CLASS, [
            MetricColumn::new("MAPPED_READS", FormatType::Long).boxed(),
            MetricColumn::new("UNMAPPED_READS", FormatType::Long).boxed(),
        ])
    }
}

impl From<PSScoreMetrics> for MetricBase {
    fn from(metrics: PSScoreMetrics) -> Self {
        let value = |v: Option<i64>| v.map_or(FormatValue::Null, FormatValue::Long);
        Self::withFields(PSScoreMetrics::CLASS, [
            MetricField::new("MAPPED_READS", value(metrics.MAPPED_READS)),
            MetricField::new("UNMAPPED_READS", value(metrics.UNMAPPED_READS)),
        ])
    }
}
