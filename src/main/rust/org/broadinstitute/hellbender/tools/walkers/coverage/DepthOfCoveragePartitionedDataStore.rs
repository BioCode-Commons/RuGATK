//! A separate depth profile for every active partition.
#![allow(non_snake_case)]
use crate::{
    coverage_utils::PartitionCounts,
    depth_of_coverage_stats::DepthOfCoverageStats,
    doc_output_type::Partition,
};
use std::collections::BTreeMap;

pub(crate) struct DepthOfCoveragePartitionedDataStore {
    coverageProfiles: BTreeMap<Partition, DepthOfCoverageStats>,
}

impl DepthOfCoveragePartitionedDataStore {
    pub(crate) fn new(
        counts: &[PartitionCounts], endpoints: &[i32], includeDeletions: bool, omitLocusTable: bool,
    ) -> Self {
        let coverageProfiles = counts.iter().map(|p| {
            (p.partition, DepthOfCoverageStats::new(
                endpoints, includeDeletions, omitLocusTable, p.names.len(),
            ))
        }).collect();
        Self { coverageProfiles }
    }

    pub(crate) fn addLocusData(&mut self, counts: &[PartitionCounts]) {
        for (profile, partition) in self.coverageProfiles.values_mut().zip(counts) {
            profile.update(&partition.counts);
        }
    }

    pub(crate) fn getCoverageByAggregationType(&self, p: Partition) -> &DepthOfCoverageStats {
        &self.coverageProfiles[&p]
    }
}
