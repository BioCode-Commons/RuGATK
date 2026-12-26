#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::createFile,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::metrics::{MetricHistogramKey, MetricsFile};
use std::io::{BufWriter, Write};

pub(crate) fn saveMetrics<K: MetricHistogramKey>(
    metricsFile: &MetricsFile<K>,
    metricsOutputPath: &str,
) -> HtsResult<()> {
    let mut out = BufWriter::new(createFile(metricsOutputPath)?);
    metricsFile
        .write(&mut out)
        .and_then(|_| out.flush())
        .map_err(|e| {
            user(format!(
                "Could not write metrics to file: {metricsOutputPath} due to {e}"
            ))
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
