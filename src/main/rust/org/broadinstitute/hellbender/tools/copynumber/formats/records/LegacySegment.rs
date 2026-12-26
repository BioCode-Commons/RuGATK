#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::{doubleHash, equalDouble},
    failure::HtsResult,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::fmt;

#[derive(Clone, Debug)]
pub struct LegacySegment {
    sampleName: String,
    interval: SimpleInterval,
    numProbes: i32,
    segmentMean: f64,
}

impl LegacySegment {
    pub fn new(
        sampleName: &str,
        interval: SimpleInterval,
        numProbes: i32,
        segmentMean: f64,
    ) -> HtsResult<Self> {
        if sampleName.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty",
            ));
        }
        if numProbes < 0 {
            return Err(illegalArgument("Number of probes must be non-negative."));
        }
        Ok(Self {
            sampleName: sampleName.to_owned(),
            interval,
            numProbes,
            segmentMean,
        })
    }

    pub fn getSampleName(&self) -> &str {
        &self.sampleName
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getNumProbes(&self) -> i32 {
        self.numProbes
    }
    pub fn getSegmentMean(&self) -> f64 {
        self.segmentMean
    }
    pub fn hashCode(&self) -> i32 {
        let sample = self
            .sampleName
            .encode_utf16()
            .fold(0_i32, |s, c| s.wrapping_mul(31).wrapping_add(i32::from(c)));
        sample
            .wrapping_mul(31)
            .wrapping_add(self.interval.hashCode())
            .wrapping_mul(31)
            .wrapping_add(self.numProbes)
            .wrapping_mul(31)
            .wrapping_add(doubleHash(self.segmentMean))
    }
}

impl PartialEq for LegacySegment {
    fn eq(&self, rhs: &Self) -> bool {
        self.sampleName == rhs.sampleName
            && self.interval == rhs.interval
            && self.numProbes == rhs.numProbes
            && equalDouble(self.segmentMean, rhs.segmentMean)
    }
}

impl Locatable for LegacySegment {
    fn getContig(&self) -> Option<&str> {
        Some(self.getContig())
    }
    fn getStart(&self) -> i32 {
        self.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getEnd()
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        self.interval.contains(Some(other))
    }
}

impl fmt::Display for LegacySegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "LegacySegment{{sampleName='{}', interval={}, numProbes={}, segmentMean={}}}",
            self.sampleName,
            self.interval,
            self.numProbes,
            double::toString(self.segmentMean)
        )
    }
}
