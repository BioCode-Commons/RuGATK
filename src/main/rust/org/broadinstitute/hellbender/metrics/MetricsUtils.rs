#![allow(non_snake_case)]
#[cfg(unix)]
use crate::bucket_utils_native::closeFile;
use crate::{
    bucket_utils_native::createFile,
    failure::{Failure, HtsResult},
    user_exception::UserException,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile},
    SAMException,
};

pub fn saveMetrics<K: MetricHistogramKey>(
    metricsFile: &MetricsFile<K>,
    metricsOutputPath: &str,
) -> HtsResult<()> {
    // BucketUtils.createFile(String) treats local output names literally.
    // MetricsFile already buffers by UTF-16 character count and flushes
    // completed sections. A byte buffer here would change error timing.
    let mut out = createFile(metricsOutputPath)?;
    let write = metricsFile.write(&mut out);
    // Close on failure as well as success. Keep the first error if both fail.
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
        UserException::new(format!("Could not write metrics to file: {metricsOutputPath}"))
    })
}

// In the chart-capable Spark tools -O is declared optional. The Java
// null check occurs at save time, after traversal, not during parsing.
pub fn saveResults<K: MetricHistogramKey>(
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
