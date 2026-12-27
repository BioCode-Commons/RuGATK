//! Interface shared by interval-aware read contexts and bounded traversals.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult, gatk_data_source::GATKDataSource, simple_interval::SimpleInterval,
    traversal_parameters::TraversalParameters,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMSequenceDictionary};

pub trait ReadsDataSource: GATKDataSource<SAMRecord> {
    fn setTraversalBounds(
        &mut self,
        intervals: &[SimpleInterval],
        traverseUnmapped: bool,
    ) -> HtsResult<()>;

    fn setTraversalBoundsForIntervals(&mut self, intervals: &[SimpleInterval]) -> HtsResult<()> {
        self.setTraversalBounds(intervals, false)
    }

    fn setTraversalBoundsFrom(&mut self, parameters: &TraversalParameters<'_>) -> HtsResult<()> {
        self.setTraversalBounds(
            parameters.getIntervalsForTraversal(),
            parameters.traverseUnmappedReads(),
        )
    }

    fn traversalIsBounded(&self) -> bool;
    fn isQueryableByInterval(&self) -> bool;
    fn queryUnmapped(&mut self) -> HtsResult<Self::Query<'_>>;
    fn getHeader(&self) -> HtsResult<&SAMFileHeader>;

    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary> {
        Ok(self.getHeader()?.getSequenceDictionary())
    }

    fn supportsSerialIteration(&self) -> bool;
    fn close(&mut self) -> HtsResult<()>;
}
