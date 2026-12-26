//! Segment assignment by interval midpoint, in segment and then coordinate order.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, copy_ratio::CopyRatio,
    copy_ratio_collection::CopyRatioCollection, copy_ratio_segment::doubleStreamSum,
    copy_ratio_state::SegmentMeans, data_collection::DataCollection, failure::HtsResult,
    index_range::IndexRange, simple_interval_collection::SimpleIntervalCollection,
};
use commons_math::inference::{Mean, Variance};
use ruhtsjdk::htsjdk::samtools::util::Interval;
use std::ops::Deref;

#[derive(Clone, Debug)]
pub struct IndexedCopyRatio {
    copyRatio: CopyRatio,
    index: usize,
    segmentIndex: usize,
}

impl IndexedCopyRatio {
    pub fn getIndex(&self) -> usize {
        self.index
    }
    pub fn getSegmentIndex(&self) -> usize {
        self.segmentIndex
    }
}

impl Deref for IndexedCopyRatio {
    type Target = CopyRatio;
    fn deref(&self) -> &Self::Target {
        &self.copyRatio
    }
}

pub struct CopyRatioSegmentedData<'a> {
    copyRatios: &'a CopyRatioCollection,
    segments: &'a SimpleIntervalCollection,
    minLog2CopyRatioValue: f64,
    maxLog2CopyRatioValue: f64,
    indexedCopyRatios: Vec<IndexedCopyRatio>,
    indexRangesPerSegment: Vec<IndexRange>,
}

impl DataCollection for CopyRatioSegmentedData<'_> {}

impl<'a> CopyRatioSegmentedData<'a> {
    pub fn new(
        copyRatios: &'a CopyRatioCollection,
        segments: &'a SimpleIntervalCollection,
    ) -> HtsResult<Self> {
        let mut minimum = None::<f64>;
        let mut maximum = None::<f64>;
        for cr in copyRatios.getRecords() {
            let v = cr.getLog2CopyRatioValue();
            if minimum.is_none_or(|m| v.total_cmp(&m).is_lt()) {
                minimum = Some(v);
            }
            if maximum.is_none_or(|m| v.total_cmp(&m).is_gt()) {
                maximum = Some(v);
            }
        }
        let mut indexedCopyRatios = Vec::with_capacity(copyRatios.size());
        let mut indexRangesPerSegment = Vec::with_capacity(segments.size());
        let detector = copyRatios.getMidpointOverlapDetector()?;
        for (segmentIndex, region) in segments.getRecords().iter().enumerate() {
            let segment = Interval::new(region.getContig(), region.getStart(), region.getEnd());
            let mut matches: Vec<_> = detector.getOverlaps(&segment).into_iter().collect();
            // Every match is on this segment's contig. Reference order within
            // one contig is determined by the start and then the end.
            matches.sort_by_key(|r| (r.getStart(), r.getEnd()));
            let first = indexedCopyRatios.len();
            indexedCopyRatios.extend(matches.into_iter().enumerate().map(|(i, copyRatio)| {
                IndexedCopyRatio {
                    copyRatio,
                    index: first + i,
                    segmentIndex,
                }
            }));
            indexRangesPerSegment.push(
                IndexRange::new(
                    i32::try_from(first).map_err(illegalArgument)?,
                    i32::try_from(indexedCopyRatios.len()).map_err(illegalArgument)?,
                )
                .map_err(illegalArgument)?,
            );
        }
        Ok(Self {
            copyRatios,
            segments,
            minLog2CopyRatioValue: minimum.unwrap_or(f64::NAN),
            maxLog2CopyRatioValue: maximum.unwrap_or(f64::NAN),
            indexedCopyRatios,
            indexRangesPerSegment,
        })
    }

    pub fn getCopyRatios(&self) -> &CopyRatioCollection {
        self.copyRatios
    }
    pub fn getSegments(&self) -> &SimpleIntervalCollection {
        self.segments
    }
    pub fn getNumSegments(&self) -> usize {
        self.segments.size()
    }
    pub fn getNumPoints(&self) -> usize {
        self.copyRatios.size()
    }
    pub fn getMinLog2CopyRatioValue(&self) -> f64 {
        self.minLog2CopyRatioValue
    }
    pub fn getMaxLog2CopyRatioValue(&self) -> f64 {
        self.maxLog2CopyRatioValue
    }
    pub fn getIndexedCopyRatios(&self) -> &[IndexedCopyRatio] {
        &self.indexedCopyRatios
    }

    pub fn getIndexedCopyRatiosInSegment(&self, segmentIndex: usize) -> &[IndexedCopyRatio] {
        let bounds = &self.indexRangesPerSegment[segmentIndex];
        &self.indexedCopyRatios[bounds.getStart() as usize..bounds.getEnd() as usize]
    }

    fn moments(&self, evaluate: fn(&[f64]) -> f64) -> impl Iterator<Item = f64> + '_ {
        let mut values = Vec::new();
        (0..self.getNumSegments()).map(move |s| {
            values.clear();
            values.extend(
                self.getIndexedCopyRatiosInSegment(s)
                    .iter()
                    .map(|cr| cr.getLog2CopyRatioValue()),
            );
            evaluate(&values)
        })
    }

    pub fn estimateVariance(&self) -> f64 {
        let mut count = 0;
        let total = doubleStreamSum(
            self.moments(Variance::evaluate)
                .filter(|v| !v.is_nan())
                .inspect(|_| count += 1),
        );
        if count == 0 {
            f64::NAN
        } else {
            total / f64::from(count)
        }
    }

    pub fn estimateSegmentMeans(&self) -> SegmentMeans {
        SegmentMeans(self.moments(Mean::evaluate).collect())
    }
}
