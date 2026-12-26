#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    util::FormatValue,
};

#[derive(Default)]
pub(crate) struct MultiLevelMetrics {
    pub(crate) SAMPLE: Option<String>,
    pub(crate) LIBRARY: Option<String>,
    pub(crate) READ_GROUP: Option<String>,
}

impl MultiLevelMetrics {
    pub(crate) fn new(
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        Self {
            SAMPLE: sample.map(str::to_owned),
            LIBRARY: library.map(str::to_owned),
            READ_GROUP: readGroup.map(str::to_owned),
        }
    }

    pub(crate) fn fields(&self) -> MetricBase {
        let nullable =
            |s: &Option<String>| s.clone().map_or(FormatValue::Null, FormatValue::String);
        MetricBase::withFields(
            "org.broadinstitute.hellbender.metrics.MultiLevelMetrics",
            [
                MetricField::new("SAMPLE", nullable(&self.SAMPLE)),
                MetricField::new("LIBRARY", nullable(&self.LIBRARY)),
                MetricField::new("READ_GROUP", nullable(&self.READ_GROUP)),
            ],
        )
    }
}
