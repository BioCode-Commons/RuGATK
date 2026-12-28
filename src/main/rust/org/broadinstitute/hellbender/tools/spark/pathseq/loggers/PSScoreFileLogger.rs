//! Metrics writer for counts supplied by the caller. No records are inspected.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metrics_utils::LoggedMetric,
    ps_score_logger::{PSScoreLogger, ReadCounts},
    ps_score_metrics::PSScoreMetrics,
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;

pub struct PSScoreFileLogger<'a> {
    metrics: PSScoreMetrics,
    rows: LoggedMetric<'a>,
}

impl<'a> PSScoreFileLogger<'a> {
    pub fn new(
        metricsFile: Option<&'a mut MetricsFile<i64>>,
        metricsOutputPath: Option<&'a str>,
    ) -> HtsResult<Self> {
        let metricsFile = metricsFile.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Score filter parameter metricsFile cannot be null".into(),
        ))?;
        let metricsOutputPath = metricsOutputPath.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Score filter parameter metricsOutputPath cannot be null".into(),
        ))?;
        Ok(Self {
            metrics: PSScoreMetrics::default(),
            rows: LoggedMetric::new(metricsFile, metricsOutputPath),
        })
    }
}

impl PSScoreLogger for PSScoreFileLogger<'_> {
    fn logReadCounts(&mut self, reads: Option<ReadCounts<'_>>) -> HtsResult<()> {
        let reads = reads.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: Score logging parameter reads cannot be null".into(),
        ))?;
        // Complete both requests before modifying either column.
        let numReads = (reads.total)()?;
        let numMappedReads = (reads.mapped)()?;
        let metrics = PSScoreMetrics {
            UNMAPPED_READS: Some(numReads.wrapping_sub(numMappedReads)),
            MAPPED_READS: Some(numMappedReads),
        };
        if self.metrics != metrics {
            self.metrics = metrics;
            self.rows.refresh(&self.metrics);
        }
        Ok(())
    }

    fn close(&mut self) -> HtsResult<()> {
        self.rows.appendAndSave(self.metrics, PSScoreMetrics::schema)
    }
}
