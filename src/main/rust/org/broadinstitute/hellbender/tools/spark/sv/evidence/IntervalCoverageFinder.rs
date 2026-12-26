//! Count reference spans on covered windows of a coordinate-sorted input.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, sv_interval::SVInterval};
use std::collections::BTreeMap;
pub(crate) const DEPTH_WINDOW_SIZE: i32 = 100_000;
pub(crate) struct CandidateCoverageInterval {
    pub(crate) interval: SVInterval,
    pub(crate) containsMaxCoveragePeak: bool,
}
#[derive(Default)]
pub(crate) struct IntervalCoverageFinder {
    intervalCoverage: BTreeMap<SVInterval, Vec<i32>>,
}
impl IntervalCoverageFinder {
    pub(crate) fn add(&mut self, read: SVInterval, contigLength: i32) -> HtsResult<()> {
        let mut start = (read.start - 1) / DEPTH_WINDOW_SIZE * DEPTH_WINDOW_SIZE + 1;
        // The final depth window ends at contigLength, not contigLength+1.
        while start < read.end && start < contigLength {
            let end = contigLength.min(start.saturating_add(DEPTH_WINDOW_SIZE));
            let interval = SVInterval::new(read.contig, start, end)?;
            let counts = self
                .intervalCoverage
                .entry(interval)
                .or_insert_with(|| vec![0; interval.getLength() as usize]);
            let left = (read.start.max(start) - start) as usize;
            let right = (read.end.min(end) - start) as usize;
            counts[left..right]
                .iter_mut()
                .for_each(|v| *v = v.wrapping_add(1));
            start = end;
        }
        Ok(())
    }
    fn getHighCoverageIntervalsInWindow(
        minFlank: i32,
        minPeak: i32,
        interval: SVInterval,
        coverageArray: &[i32],
        out: &mut Vec<CandidateCoverageInterval>,
    ) -> HtsResult<()> {
        let mut regionStart = None;
        let mut foundHighRegion = false;
        for (i, &depth) in coverageArray.iter().enumerate() {
            if depth >= minFlank {
                if regionStart.is_none() {
                    regionStart = Some(i as i32);
                    foundHighRegion = false;
                }
                foundHighRegion |= depth >= minPeak;
            } else if let Some(start) = regionStart.take() {
                if foundHighRegion || start == 0 {
                    out.push(CandidateCoverageInterval {
                        interval: SVInterval::new(
                            interval.contig,
                            interval.start + start,
                            interval.start + i as i32,
                        )?,
                        containsMaxCoveragePeak: foundHighRegion,
                    });
                }
            }
        }
        if let Some(start) = regionStart {
            out.push(CandidateCoverageInterval {
                interval: SVInterval::new(interval.contig, interval.start + start, interval.end)?,
                containsMaxCoveragePeak: foundHighRegion,
            });
        }
        Ok(())
    }
    pub(crate) fn getCandidates(
        self,
        minFlank: i32,
        minPeak: i32,
    ) -> HtsResult<Vec<CandidateCoverageInterval>> {
        let mut regions = Vec::new();
        for (interval, coverage) in self.intervalCoverage {
            Self::getHighCoverageIntervalsInWindow(
                minFlank,
                minPeak,
                interval,
                &coverage,
                &mut regions,
            )?;
        }
        Ok(regions)
    }
}
