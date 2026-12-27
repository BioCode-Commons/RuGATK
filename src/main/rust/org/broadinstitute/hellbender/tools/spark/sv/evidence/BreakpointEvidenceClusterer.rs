//! Streaming, order-sensitive clustering of validated breakpoint evidence.
#![allow(non_snake_case)]
use crate::{
    partition_crossing_checker::PartitionCrossingChecker,
    sv_breakpoint_evidence::Evidence,
    sv_interval::SVInterval,
};

pub struct BreakpointEvidenceClusterer {
    gapSize: i32,
    partitionCrossingChecker: PartitionCrossingChecker,
    curInterval: Option<SVInterval>,
    curWeight: i32,
}
impl BreakpointEvidenceClusterer {
    pub fn new(gapSize: i32, partitionCrossingChecker: PartitionCrossingChecker) -> Self {
        Self {gapSize, partitionCrossingChecker, curInterval: None, curWeight: 0}
    }
    pub fn apply(&mut self, evidence: Evidence) -> impl Iterator<Item=Evidence> {
        let location = evidence.getLocation();
        let mut output = [None, None];
        if self.partitionCrossingChecker.onBoundary(location) {
            output[0] = self.curInterval.take().map(|span| Evidence::new(span, self.curWeight, true));
            output[1] = Some(evidence);
        } else {
            match self.curInterval {
                Some(previous) if previous.gapLen(location) < self.gapSize => {
                    self.curInterval = Some(previous.join(location));
                    self.curWeight = self.curWeight.wrapping_add(evidence.getWeight());
                }
                previous => {
                    output[0] = previous.map(|span| Evidence::new(span, self.curWeight, true));
                    self.curInterval = Some(location);
                    self.curWeight = evidence.getWeight();
                }
            }
        }
        output.into_iter().flatten()
    }
}
