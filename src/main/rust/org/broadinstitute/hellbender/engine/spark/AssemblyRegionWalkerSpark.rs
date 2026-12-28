//! Interval planning and dispatch. Partition scheduling, storage and
//! distribution of the evaluator are supplied by the execution backend.
#![allow(non_snake_case)]
use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_read_shard_argument_collection::AssemblyRegionReadShardArgumentCollection,
    failure::{Failure, HtsResult},
    shard::divideIntervalIntoShards,
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
#[derive(Default)]
pub struct AssemblyRegionWalkerSpark {
    pub shardingArgs: AssemblyRegionReadShardArgumentCollection,
    pub assemblyRegionArgs: AssemblyRegionArgumentCollection,
    pub shuffle: bool,
    pub strict: bool,
    intervalShards: Vec<ShardBoundary>,
}
impl AssemblyRegionWalkerSpark {
    pub fn requiresReads(&self) -> bool {
        true
    }
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn getDefaultReadFilters(&self) -> [&'static str; 2] {
        ["WellformedReadFilter", "MappedReadFilter"]
    }
    /// Hand off the completed plan without copying every shard.
    pub(crate) fn takeIntervalShards(&mut self) -> Vec<ShardBoundary> {
        std::mem::take(&mut self.intervalShards)
    }
    pub fn intervalShards(&self) -> &[ShardBoundary] {
        &self.intervalShards
    }
    pub fn editIntervals(
        &mut self,
        rawIntervals: Option<&[SimpleInterval]>,
        dict: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        let all;
        let intervals = if let Some(raw) = rawIntervals {
            raw
        } else {
            all = dict
                .getSequences()
                .iter()
                .map(|s| {
                    SimpleInterval::new(s.getSequenceName(), 1, s.getSequenceLength())
                        .map_err(|e| Failure(3, e.to_string()))
                })
                .collect::<HtsResult<Vec<_>>>()?;
            &all
        };
        let padding = self.shardingArgs.readShardPadding;
        let mut boundaries = Vec::new();
        for interval in intervals {
            let mut shards =
                divideIntervalIntoShards(interval, self.shardingArgs.readShardSize, padding, dict)?;
            while let Some(shard) = shards.nextBoundary()? {
                boundaries.push(shard);
            }
        }
        self.intervalShards = boundaries;
        intervals
            .iter()
            .map(|i| {
                let n = dict
                    .getSequence(i.getContig())
                    .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
                    .getSequenceLength();
                i.expandWithinContig(padding, n)
                    .map_err(|e| Failure(3, e.to_string()))?
                    .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
            })
            .collect()
    }
    /// Both callbacks receive the complete interval plan. The fast walker
    /// always disables pileup retention, as in GATK's Spark entry point.
    pub fn getAssemblyRegions<T>(
        &self,
        strict: impl FnOnce(&Self) -> HtsResult<T>,
        fast: impl FnOnce(&Self, bool) -> HtsResult<T>,
    ) -> HtsResult<T> {
        if self.strict {
            strict(self)
        } else {
            fast(self, false)
        }
    }
}
