//! The cursor advances monotonically within one sorted partition of reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    qname_and_interval::QNameAndInterval,
    sv_interval::SVInterval,
    sv_interval_tree::SVIntervalTree,
    sv_read_filter::SVReadFilter,
    sv_read_metadata::ReadMetadata,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};

pub struct QNameFinder<'a> {
    header: &'a SAMFileHeader,
    intervals: Vec<SVInterval>,
    highCoverageSubIntervals: SVIntervalTree,
    intervalsIndex: usize,
}

impl<'a> QNameFinder<'a> {
    pub(crate) fn forScan(header:&'a SAMFileHeader, intervals:&[SVInterval], high:&SVIntervalTree)->Self {
        Self {header,intervals:intervals.to_vec(),highCoverageSubIntervals:high.clone(),intervalsIndex:0}
    }
    // Only the contig dictionary from ReadMetadata is needed by this stage.
    // Preserve caller order, including overlapping intervals. Only the first
    // remaining interval is tested by the original QNameFinder.
    pub fn new(
        header: &'a SAMFileHeader,
        intervals: &[(i32,i32,i32)],
        highCoverageSubIntervals: &[(i32,i32,i32)],
    ) -> HtsResult<Self> {
        let spans = |items: &[(i32,i32,i32)]| items.iter()
            .map(|&(c,s,e)| SVInterval::new(c,s,e)).collect::<HtsResult<Vec<_>>>();
        let high = spans(highCoverageSubIntervals)?;
        if !high.windows(2).all(|w| w[0].isUpstreamOf(w[1])) {
            return Err(Failure(2,"Expected sorted, disjoint high-coverage intervals".into()));
        }
        Ok(Self {
            header,
            intervals: spans(intervals)?,
            highCoverageSubIntervals: SVIntervalTree::fromDisjoint(high),
            intervalsIndex: 0,
        })
    }

    pub fn apply(&mut self, read: &SAMRecord) -> HtsResult<Option<QNameAndInterval>> {
        if !SVReadFilter::isMapped(read) {
            return Ok(None);
        }
        let contig = ReadMetadata::contigID(self.header, read.getReferenceName())?;
        let start = read.getAlignmentStart();
        while let Some(interval) = self.intervals.get(self.intervalsIndex) {
            if interval.contig > contig || (interval.contig == contig && interval.end > start) {
                break;
            }
            self.intervalsIndex += 1;
        }
        let Some(interval) = self.intervals.get(self.intervalsIndex) else {
            return Ok(None);
        };
        let invalid = |e: String| Failure(3,e);
        let unclipped = SVInterval::new(
            contig,
            read.getUnclippedStart().map_err(|e| invalid(e.to_string()))?.max(0),
            read.getUnclippedEnd().map_err(|e| invalid(e.to_string()))?,
        )?;
        if !interval.overlaps(unclipped) {
            return Ok(None);
        }
        let clipped = SVInterval::new(
            contig, start, read.getAlignmentEnd().map_err(|e| invalid(e.to_string()))?,
        )?;
        if SVReadFilter::containedInRegionToIgnore(clipped, &self.highCoverageSubIntervals) {
            return Ok(None);
        }
        let name = read.getReadName().ok_or_else(|| Failure(3,"java.lang.NullPointerException".into()))?;
        Ok(Some(QNameAndInterval::new(name, self.intervalsIndex as i32)))
    }
}
