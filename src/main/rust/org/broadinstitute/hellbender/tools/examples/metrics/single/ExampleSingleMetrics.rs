use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricField};
#[derive(Default)]
pub(super) struct ExampleSingleMetrics {
    NUMREADS: i32,
}
impl ExampleSingleMetrics {
    pub(super) fn addRead(&mut self) {
        self.NUMREADS = self.NUMREADS.wrapping_add(1);
    }
    pub(super) fn finish(self) -> MetricBase {
        MetricBase::withFields(
            "org.broadinstitute.hellbender.tools.examples.metrics.single.ExampleSingleMetrics",
            [MetricField::new("NUMREADS", self.NUMREADS)],
        )
    }
}
