//! Header libraries, including read groups with no reads in the traversal.
#![allow(non_snake_case)]
use crate::gatk_duplication_metrics::GATKDuplicationMetrics;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord};
use std::collections::HashMap;

pub(crate) const UNKNOWN_LIBRARY: &str = "Unknown Library";

fn getReadGroupLibraryName(group: &SAMReadGroupRecord) -> &str {
    group.getLibrary().unwrap_or(UNKNOWN_LIBRARY)
}
pub(crate) fn getLibraryName<'a>(header: &'a SAMFileHeader, group: Option<&str>) -> &'a str {
    header
        .getReadGroup(group)
        .map_or(UNKNOWN_LIBRARY, getReadGroupLibraryName)
}
pub(crate) fn getMetricsByLibraryMap(
    header: &SAMFileHeader,
) -> HashMap<String, GATKDuplicationMetrics> {
    let mut metrics = HashMap::new();
    for group in header.getReadGroups() {
        metrics
            .entry(getReadGroupLibraryName(group).to_owned())
            .or_default();
    }
    metrics
}
