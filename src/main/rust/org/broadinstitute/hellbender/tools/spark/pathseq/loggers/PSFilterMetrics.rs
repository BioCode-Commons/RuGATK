//! Nullable java.lang.Long fields in the declaration order used by MetricsFile.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricColumn, MetricField, MetricSchema},
    util::{FormatType, FormatValue},
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PSFilterMetrics {
    pub PRIMARY_READS: Option<i64>,
    pub READS_AFTER_PREALIGNED_HOST_FILTER: Option<i64>,
    pub READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER: Option<i64>,
    pub READS_AFTER_HOST_FILTER: Option<i64>,
    pub READS_AFTER_DEDUPLICATION: Option<i64>,
    pub FINAL_PAIRED_READS: Option<i64>,
    pub FINAL_UNPAIRED_READS: Option<i64>,
    pub FINAL_TOTAL_READS: Option<i64>,
    pub LOW_QUALITY_OR_LOW_COMPLEXITY_READS_FILTERED: Option<i64>,
    pub HOST_READS_FILTERED: Option<i64>,
    pub DUPLICATE_READS_FILTERED: Option<i64>,
}

impl PSFilterMetrics {
    const CLASS: &'static str =
        "org.broadinstitute.hellbender.tools.spark.pathseq.loggers.PSFilterMetrics";

    pub fn computeDerivedMetrics(&mut self) -> HtsResult<()> {
        let (Some(primary), Some(prealigned), Some(quality), Some(host), Some(total), Some(paired)) = (
            self.PRIMARY_READS,
            self.READS_AFTER_PREALIGNED_HOST_FILTER,
            self.READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER,
            self.READS_AFTER_HOST_FILTER,
            self.READS_AFTER_DEDUPLICATION,
            self.FINAL_PAIRED_READS,
        ) else {
            return Err(Failure(3, concat!(
                "java.lang.IllegalStateException: Cannot compute metrics if primary, pre-aligned ",
                "host, quality, host, duplicate, or final paired read counts are not initialized"
            ).into()));
        };
        self.FINAL_TOTAL_READS = Some(total);
        self.FINAL_UNPAIRED_READS = Some(total.wrapping_sub(paired));
        self.LOW_QUALITY_OR_LOW_COMPLEXITY_READS_FILTERED = Some(prealigned.wrapping_sub(quality));
        self.HOST_READS_FILTERED = Some(
            primary.wrapping_sub(prealigned).wrapping_add(quality).wrapping_sub(host),
        );
        self.DUPLICATE_READS_FILTERED = Some(host.wrapping_sub(total));
        Ok(())
    }

    fn columns(&self) -> [(&'static str, Option<i64>); 11] {
        macro_rules! column {
            ($field:ident) => { (stringify!($field), self.$field) };
        }
        [
            column!(PRIMARY_READS),
            column!(READS_AFTER_PREALIGNED_HOST_FILTER),
            column!(READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER),
            column!(READS_AFTER_HOST_FILTER),
            column!(READS_AFTER_DEDUPLICATION),
            column!(FINAL_PAIRED_READS),
            column!(FINAL_UNPAIRED_READS),
            column!(FINAL_TOTAL_READS),
            column!(LOW_QUALITY_OR_LOW_COMPLEXITY_READS_FILTERED),
            column!(HOST_READS_FILTERED),
            column!(DUPLICATE_READS_FILTERED),
        ]
    }

    pub fn schema() -> MetricSchema {
        MetricSchema::new(
            Self::CLASS,
            Self::default().columns().into_iter().map(|(name, _)| {
                MetricColumn::new(name, FormatType::Long).boxed()
            }),
        )
    }
}

impl From<PSFilterMetrics> for MetricBase {
    fn from(metrics: PSFilterMetrics) -> Self {
        Self::withFields(
            PSFilterMetrics::CLASS,
            metrics.columns().into_iter().map(|(name, value)| {
                MetricField::new(name, value.map_or(FormatValue::Null, FormatValue::Long))
            }),
        )
    }
}
