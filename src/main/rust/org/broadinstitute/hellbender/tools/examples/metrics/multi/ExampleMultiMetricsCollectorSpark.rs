use super::{
    multi_args::ExampleMultiMetricsArgumentCollection,
    multi_collector::ExampleMultiMetricsCollector,
};
use crate::{
    failure::{Failure, HtsResult},
    metrics_collector_spark::MetricsCollectorSpark,
    metrics_utils::saveMetrics,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMFileHeader, SAMRecord};
pub(super) struct ExampleMultiMetricsCollectorSpark<'a> {
    output: &'a str,
    file: MetricsFile<i32>,
    collector: ExampleMultiMetricsCollector,
    empty: bool,
}
impl<'a> MetricsCollectorSpark for ExampleMultiMetricsCollectorSpark<'a> {
    type Inputs = ExampleMultiMetricsArgumentCollection<'a>;
    fn initialize(
        args: Self::Inputs,
        header: &SAMFileHeader,
        headers: &[String],
    ) -> HtsResult<Self> {
        Ok(Self {
            output: args.base.output,
            file: super::metricsFile(headers)?,
            collector: ExampleMultiMetricsCollector::initialize(&args, header),
            empty: true,
        })
    }
    fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.empty = false;
        self.collector.acceptRecord(read)
    }
    fn saveMetrics(mut self, _: &str) -> HtsResult<()> {
        if self.empty {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: No valid reads found in input file.".into()));
        }
        self.collector.finish(&mut self.file)?;
        saveMetrics(&self.file, self.output)
    }
}
