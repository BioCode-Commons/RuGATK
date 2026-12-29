//! Rust imports into a local GenomicsDB workspace.
use rugatk_genomicsdb::loader::vcf2tiledb::ImportPlan as Plan;
#[path = "GenomicsDBImport/native/metadata.rs"]
pub mod metadata;
#[path = "GenomicsDBImport/native/streams.rs"]
mod streams;

#[allow(non_snake_case)]
pub(crate) fn assertGVCFHasOnlyOneSample(variantPath: &str, n: i32) -> Result<(), String> {
    if n != 1 {
        return Err(format!("Input GVCF: {variantPath} was expected to contain a single sample but actually contained {n} samples."));
    }
    Ok(())
}

#[allow(non_snake_case)]
pub(crate) fn initializeIntervalsFromDictionary(
    args: &crate::joint_arguments::JointArguments,
    dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    mergeInputIntervals: bool,
) -> crate::failure::HtsResult<Vec<(String, i32, i32)>> {
    use crate::failure::Failure;
    if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
        return Err(Failure(2, "No intervals specified".into()));
    }
    let intervals = args.traversal_intervals(dictionary, mergeInputIntervals)?;
    Ok(intervals.into_iter().map(|interval| {
        (interval.getContig().to_owned(), interval.getStart(), interval.getEnd())
    }).collect())
}
