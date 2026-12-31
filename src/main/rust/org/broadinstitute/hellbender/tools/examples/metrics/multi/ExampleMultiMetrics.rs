use crate::multi_level_metrics::MultiLevelMetrics;
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricField};
pub(super) struct ExampleMultiMetrics {
    level: MultiLevelMetrics,
    NUMREADS: i32,
}
impl ExampleMultiMetrics {
    pub(super) fn new(level: MultiLevelMetrics) -> Self {
        Self { level, NUMREADS: 0 }
    }
    pub(super) fn addRead(&mut self) {
        self.NUMREADS = self.NUMREADS.wrapping_add(1);
    }
    pub(super) fn finish(self) -> MetricBase {
        MetricBase::withInheritedFields(
            "org.broadinstitute.hellbender.tools.examples.metrics.multi.ExampleMultiMetrics",
            vec![MetricField::new("NUMREADS", self.NUMREADS)],
            self.level.fields(),
        )
    }
}
