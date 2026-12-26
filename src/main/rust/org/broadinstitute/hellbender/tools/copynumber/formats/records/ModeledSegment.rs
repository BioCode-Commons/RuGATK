#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    decile::Decile,
    decile_collection::DecileCollection,
    failure::HtsResult,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::fmt;

#[derive(Clone, Debug)]
pub struct SimplePosteriorSummary {
    decile10: f64,
    decile50: f64,
    decile90: f64,
}

impl SimplePosteriorSummary {
    pub fn new(decile10: f64, decile50: f64, decile90: f64) -> Self {
        Self {
            decile10,
            decile50,
            decile90,
        }
    }
    pub fn fromSamples(samples: &[f64]) -> HtsResult<Self> {
        let deciles = DecileCollection::new(samples)?;
        Ok(Self::new(
            deciles.get(Decile::DECILE_10),
            deciles.get(Decile::DECILE_50),
            deciles.get(Decile::DECILE_90),
        ))
    }
    pub fn getDecile10(&self) -> f64 {
        self.decile10
    }
    pub fn getDecile50(&self) -> f64 {
        self.decile50
    }
    pub fn getDecile90(&self) -> f64 {
        self.decile90
    }
}

impl fmt::Display for SimplePosteriorSummary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "SimplePosteriorSummary{{decile10={}, decile50={}, decile90={}}}",
            double::toString(self.decile10),
            double::toString(self.decile50),
            double::toString(self.decile90)
        )
    }
}

#[derive(Clone, Debug)]
pub struct ModeledSegment {
    interval: SimpleInterval,
    numPointsCopyRatio: i32,
    numPointsAlleleFraction: i32,
    log2CopyRatioSimplePosteriorSummary: SimplePosteriorSummary,
    minorAlleleFractionSimplePosteriorSummary: SimplePosteriorSummary,
}

impl ModeledSegment {
    pub fn new(
        interval: SimpleInterval,
        numPointsCopyRatio: i32,
        numPointsAlleleFraction: i32,
        log2CopyRatioSimplePosteriorSummary: SimplePosteriorSummary,
        minorAlleleFractionSimplePosteriorSummary: SimplePosteriorSummary,
    ) -> HtsResult<Self> {
        if numPointsCopyRatio <= 0 && numPointsAlleleFraction <= 0 {
            return Err(illegalArgument(format!(
                "Number of copy-ratio points or number of allele-fraction points must be positive: {interval}"
            )));
        }
        Ok(Self {
            interval,
            numPointsCopyRatio,
            numPointsAlleleFraction,
            log2CopyRatioSimplePosteriorSummary,
            minorAlleleFractionSimplePosteriorSummary,
        })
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
    pub fn getNumPointsCopyRatio(&self) -> i32 {
        self.numPointsCopyRatio
    }
    pub fn getNumPointsAlleleFraction(&self) -> i32 {
        self.numPointsAlleleFraction
    }
    pub fn getLog2CopyRatioSimplePosteriorSummary(&self) -> &SimplePosteriorSummary {
        &self.log2CopyRatioSimplePosteriorSummary
    }
    pub fn getMinorAlleleFractionSimplePosteriorSummary(&self) -> &SimplePosteriorSummary {
        &self.minorAlleleFractionSimplePosteriorSummary
    }
}

impl Locatable for ModeledSegment {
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

impl fmt::Display for ModeledSegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.interval.fmt(f)
    }
}
