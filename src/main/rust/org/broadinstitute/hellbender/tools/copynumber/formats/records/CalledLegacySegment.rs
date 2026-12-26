#![allow(non_snake_case)]
use crate::{
    called_copy_ratio_segment::Call,
    failure::HtsResult,
    legacy_segment::LegacySegment,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::{fmt, ops::Deref};

#[derive(Clone, Debug, PartialEq)]
pub struct CalledLegacySegment {
    segment: LegacySegment,
    call: Call,
}

impl CalledLegacySegment {
    pub fn new(
        sampleName: &str,
        interval: SimpleInterval,
        numProbes: i32,
        segmentMean: f64,
        call: Call,
    ) -> HtsResult<Self> {
        Ok(Self {
            segment: LegacySegment::new(sampleName, interval, numProbes, segmentMean)?,
            call,
        })
    }
    pub fn getCall(&self) -> Call {
        self.call
    }
}

impl Deref for CalledLegacySegment {
    type Target = LegacySegment;
    fn deref(&self) -> &Self::Target {
        &self.segment
    }
}

impl Locatable for CalledLegacySegment {
    fn getContig(&self) -> Option<&str> {
        Some(self.segment.getContig())
    }
    fn getStart(&self) -> i32 {
        self.segment.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.segment.getEnd()
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        self.segment.contains(other)
    }
}

impl fmt::Display for CalledLegacySegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "CalledLegacySegment{{interval={}, numPoints={}, meanLog2CopyRatio={}, call={:?}}}",
            self.getInterval(),
            self.getNumProbes(),
            double::toString(self.getSegmentMean()),
            self.call
        )
    }
}
