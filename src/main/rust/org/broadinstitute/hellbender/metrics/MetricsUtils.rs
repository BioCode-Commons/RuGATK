#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricHistogramKey, MetricSchema, MetricsFile},
    SAMException,
};
use crate::bucket_utils_native::createFile;
#[cfg(unix)]
use crate::bucket_utils_native::closeFile;

pub(crate) fn saveMetrics<K: MetricHistogramKey>(
    metricsFile: &MetricsFile<K>,
    metricsOutputPath: &str,
) -> HtsResult<()> {
    let mut out = createFile(metricsOutputPath)?;
    // MetricsFile buffers and flushes by Java character count. A second
    // BufWriter here would change when failures become visible.
    let write = metricsFile.write(&mut out);
    // Close even after a failed write. Java try-with-resources reports
    // the first failure when both operations fail.
    #[cfg(unix)]
    let write = write.and(closeFile(out));
    #[cfg(not(unix))]
    drop(out);
    write.map_err(|error| {
        if let Some(cause) = error.get_ref().and_then(|e| e.downcast_ref::<SAMException>()) {
            if cause.getClassName() == "java.lang.IllegalArgumentException" {
                return Failure(3, format!(
                    "{}: {}", cause.getClassName(), cause.getMessage().unwrap_or("")
                ));
            }
        }
        user(format!("Could not write metrics to file: {metricsOutputPath}"))
    })
}

// In the chart-capable Spark tools -O is declared optional. The Java
// null check occurs at save time, after traversal, not during parsing.
pub(crate) fn saveResults<K: MetricHistogramKey>(
    file: &MetricsFile<K>,
    output: Option<&str>,
) -> HtsResult<()> {
    let output = output.ok_or_else(|| {
        Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        )
    })?;
    saveMetrics(file, output)
}

// Java MetricsFile.addMetric retains a reference to the same mutable bean
// on each close. This borrow excludes other appends for the logger's lifetime.
pub(crate) struct LoggedMetric<'a> {
    file: &'a mut MetricsFile<i64>,
    first: usize,
    path: &'a str,
}

impl<'a> LoggedMetric<'a> {
    pub(crate) fn new(file: &'a mut MetricsFile<i64>, path: &'a str) -> Self {
        Self { first: file.getMetrics().len(), file, path }
    }

    pub(crate) fn hasRows(&self) -> bool {
        self.first < self.file.getMetrics().len()
    }

    // The caller may recover the file without calling close again. Reflect
    // successful in-memory changes immediately, even after a failed write.
    pub(crate) fn refresh<M: Copy + Into<MetricBase>>(&mut self, metric: &M) {
        if self.hasRows() {
            self.file.getMetricsMut()[self.first..].fill((*metric).into());
        }
    }

    pub(crate) fn appendAndSave(
        &mut self,
        metric: impl Into<MetricBase>,
        schema: fn() -> MetricSchema,
    ) -> HtsResult<()> {
        if !self.hasRows() {
            self.file.registerSchema(schema());
        }
        self.file.addMetric(metric.into());
        saveMetrics(self.file, self.path)
    }
}
