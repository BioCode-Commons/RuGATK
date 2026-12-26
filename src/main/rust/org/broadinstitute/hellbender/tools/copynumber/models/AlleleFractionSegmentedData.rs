#![allow(non_snake_case)]
use crate::{
    allelic_count::AllelicCount, allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument, data_collection::DataCollection,
    failure::HtsResult, index_range::IndexRange,
    simple_interval_collection::SimpleIntervalCollection,
};
use ruhtsjdk::htsjdk::samtools::util::Interval;
use std::ops::Deref;

#[derive(Clone, Debug)]
pub struct IndexedAllelicCount<'a> {
    allelicCount: &'a AllelicCount,
    index: usize,
    segmentIndex: usize,
}

impl IndexedAllelicCount<'_> {
    pub fn getIndex(&self) -> usize {
        self.index
    }
    pub fn getSegmentIndex(&self) -> usize {
        self.segmentIndex
    }
}

impl Deref for IndexedAllelicCount<'_> {
    type Target = AllelicCount;
    fn deref(&self) -> &Self::Target {
        self.allelicCount
    }
}

pub struct AlleleFractionSegmentedData<'a> {
    allelicCounts: &'a AllelicCountCollection,
    segments: &'a SimpleIntervalCollection,
    indexedAllelicCounts: Vec<IndexedAllelicCount<'a>>,
    indexRangesPerSegment: Vec<IndexRange>,
}

impl DataCollection for AlleleFractionSegmentedData<'_> {}

impl<'a> AlleleFractionSegmentedData<'a> {
    pub fn new(
        allelicCounts: &'a AllelicCountCollection,
        segments: &'a SimpleIntervalCollection,
    ) -> HtsResult<Self> {
        let mut indexedAllelicCounts = Vec::with_capacity(allelicCounts.size());
        let mut indexRangesPerSegment = Vec::with_capacity(segments.size());
        let detector = allelicCounts.getOverlapDetector()?;
        for (segmentIndex, s) in segments.getRecords().iter().enumerate() {
            let region = Interval::new(s.getContig(), s.getStart(), s.getEnd());
            let mut matches: Vec<_> = detector.getOverlaps(&region).into_iter().collect();
            matches.sort_unstable();
            let first = indexedAllelicCounts.len();
            indexedAllelicCounts.extend(matches.into_iter().enumerate().map(|(i, row)| {
                IndexedAllelicCount {
                    allelicCount: &allelicCounts.getRecords()[row],
                    index: first + i,
                    segmentIndex,
                }
            }));
            indexRangesPerSegment.push(
                IndexRange::new(
                    i32::try_from(first).map_err(illegalArgument)?,
                    i32::try_from(indexedAllelicCounts.len()).map_err(illegalArgument)?,
                )
                .map_err(illegalArgument)?,
            );
        }
        Ok(Self {
            allelicCounts,
            segments,
            indexedAllelicCounts,
            indexRangesPerSegment,
        })
    }

    pub fn getAllelicCounts(&self) -> &AllelicCountCollection {
        self.allelicCounts
    }
    pub fn getSegments(&self) -> &SimpleIntervalCollection {
        self.segments
    }
    pub fn getNumSegments(&self) -> usize {
        self.segments.size()
    }
    pub fn getNumPoints(&self) -> usize {
        self.allelicCounts.size()
    }
    pub fn getIndexedAllelicCounts(&self) -> &[IndexedAllelicCount<'a>] {
        &self.indexedAllelicCounts
    }
    pub fn getIndexedAllelicCountsInSegment(
        &self,
        segmentIndex: usize,
    ) -> &[IndexedAllelicCount<'a>] {
        let r = &self.indexRangesPerSegment[segmentIndex];
        &self.indexedAllelicCounts[r.getStart() as usize..r.getEnd() as usize]
    }
}
