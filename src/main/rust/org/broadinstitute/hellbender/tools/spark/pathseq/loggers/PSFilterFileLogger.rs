//! File-backed counters. Incoming actions supply counts only.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metrics_utils::LoggedMetric,
    ps_filter_logger::{PSFilterLogger, ReadCount},
    ps_filter_metrics::PSFilterMetrics,
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;

pub struct PSFilterFileLogger<'a> {
    metrics: PSFilterMetrics,
    rows: LoggedMetric<'a>,
}

impl<'a> PSFilterFileLogger<'a> {
    pub fn new(
        metricsFile: Option<&'a mut MetricsFile<i64>>,
        metricsOutputPath: Option<&'a str>,
    ) -> HtsResult<Self> {
        let metricsFile = metricsFile.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Filter logger parameter metricsFile cannot be null".into(),
        ))?;
        let metricsOutputPath = metricsOutputPath.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Filter logger parameter metricsOutputPath cannot be null".into(),
        ))?;
        Ok(Self {
            metrics: PSFilterMetrics::default(),
            rows: LoggedMetric::new(metricsFile, metricsOutputPath),
        })
    }

    fn record(
        &mut self,
        reads: ReadCount<'_>,
        field: fn(&mut PSFilterMetrics) -> &mut Option<i64>,
    ) -> HtsResult<()> {
        let count = reads.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Filter logging parameter reads cannot be null".into(),
        ))?;
        let value = Some(count()?);
        let slot = field(&mut self.metrics);
        if *slot != value {
            *slot = value;
            self.rows.refresh(&self.metrics);
        }
        Ok(())
    }
}

impl PSFilterLogger for PSFilterFileLogger<'_> {
    fn logPrimaryReads(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.PRIMARY_READS)
    }

    fn logReadsAfterPrealignedHostFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.READS_AFTER_PREALIGNED_HOST_FILTER)
    }

    fn logReadsAfterQualityFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER)
    }

    fn logReadsAfterHostFilter(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.READS_AFTER_HOST_FILTER)
    }

    fn logReadsAfterDeduplication(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.READS_AFTER_DEDUPLICATION)
    }

    fn logFinalPairedReads(&mut self, reads: ReadCount<'_>) -> HtsResult<()> {
        self.record(reads, |m| &mut m.FINAL_PAIRED_READS)
    }

    fn close(&mut self) -> HtsResult<()> {
        // In Java derived fields in prior rows stay unchanged until close.
        let before = self.rows.hasRows().then(|| self.metrics);
        self.metrics.computeDerivedMetrics()?;
        if before.is_some_and(|previous| previous != self.metrics) {
            self.rows.refresh(&self.metrics);
        }
        self.rows.appendAndSave(self.metrics, PSFilterMetrics::schema)
    }
}
