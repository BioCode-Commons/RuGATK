//! Spark's partition-scoped transformer, reused for every local record.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_arguments::ApplyBQSRArgumentCollection, bqsr_read_transformer::BQSRReadTransformer,
    failure::HtsResult, reads_spark_source::ReadsSparkSource,
    recalibration_report::RecalibrationReport,
};
pub(crate) fn apply(
    reads: &mut ReadsSparkSource,
    report: RecalibrationReport,
    args: ApplyBQSRArgumentCollection,
) -> HtsResult<()> {
    let mut transformer = BQSRReadTransformer::new(reads.sharedHeader(), report, args)?;
    let mut previous = reads.transform.take();
    reads.transform = Some(Box::new(move |read| {
        if let Some(operation) = &mut previous {
            operation(read)?;
        }
        transformer.apply(read)
    }));
    Ok(())
}
