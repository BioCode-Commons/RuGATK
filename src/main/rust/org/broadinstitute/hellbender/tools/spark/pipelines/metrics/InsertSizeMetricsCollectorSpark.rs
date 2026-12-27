#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    insert_size_metrics_argument_collection::InsertSizeMetricsArgumentCollection,
    insert_size_metrics_collector::InsertSizeMetricsCollector,
    metrics_collector_spark::MetricsCollectorSpark,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricsFile, StringHeader},
    SAMFileHeader, SAMRecord,
};

pub(crate) struct InsertSizeMetricsCollectorSpark<'a> {
    collector: InsertSizeMetricsCollector<'a>,
    metricsFile: MetricsFile<i32>,
    empty: bool,
}

impl<'a> MetricsCollectorSpark for InsertSizeMetricsCollectorSpark<'a> {
    type Inputs = InsertSizeMetricsArgumentCollection<'a>;

    fn initialize(
        args: Self::Inputs,
        header: &SAMFileHeader,
        defaultHeaders: &[String],
    ) -> HtsResult<Self> {
        let collector = InsertSizeMetricsCollector::initialize(args, header)?;
        let mut metricsFile = MetricsFile::<i32>::new();
        for header in defaultHeaders {
            metricsFile
                .addHeader(StringHeader::withValue(header).map_err(|e| Failure(3, e.to_string()))?);
        }
        Ok(Self {
            collector,
            metricsFile,
            empty: true,
        })
    }

    fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.empty = false;
        self.collector.acceptRecord(read)
    }

    fn saveMetrics(mut self, inputBaseName: &str) -> HtsResult<()> {
        if self.empty {
            return Err(Failure(3,
            "org.broadinstitute.hellbender.exceptions.GATKException: No valid reads found in input file.".into()));
        }
        self.collector.finish(&mut self.metricsFile, inputBaseName)
    }
}
