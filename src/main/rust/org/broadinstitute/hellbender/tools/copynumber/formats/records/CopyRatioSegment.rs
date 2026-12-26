#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::{doubleHash, equalDouble, CopyRatio},
    failure::HtsResult,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::fmt;

#[derive(Clone, Debug)]
pub struct CopyRatioSegment {
    interval: SimpleInterval,
    numPoints: i32,
    meanLog2CopyRatio: f64,
}

impl CopyRatioSegment {
    pub fn new(
        interval: SimpleInterval,
        numPoints: i32,
        meanLog2CopyRatio: f64,
    ) -> HtsResult<Self> {
        if numPoints < 0 {
            return Err(illegalArgument(
                "Number of copy-ratio points must be non-negative.",
            ));
        }
        Ok(Self {
            interval,
            numPoints,
            meanLog2CopyRatio,
        })
    }

    pub fn fromCopyRatios(interval: SimpleInterval, denoised: &[CopyRatio]) -> HtsResult<Self> {
        let numPoints = i32::try_from(denoised.len()).map_err(illegalArgument)?;
        let mean = if denoised.is_empty() {
            f64::NAN
        } else {
            doubleStreamSum(denoised.iter().map(CopyRatio::getLog2CopyRatioValue))
                / f64::from(numPoints)
        };
        Self::new(interval, numPoints, mean)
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
    pub fn getNumPoints(&self) -> i32 {
        self.numPoints
    }
    pub fn getMeanLog2CopyRatio(&self) -> f64 {
        self.meanLog2CopyRatio
    }
    pub fn hashCode(&self) -> i32 {
        self.interval
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.numPoints)
            .wrapping_mul(31)
            .wrapping_add(doubleHash(self.meanLog2CopyRatio))
    }
}

/// Ordered DoubleStream.sum/average compensation and same-sign infinity fallback.
pub(crate) fn doubleStreamSum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut compensation, mut simple) = (0.0, 0.0, 0.0);
    for value in values {
        let adjusted = value - compensation;
        let next = total + adjusted;
        compensation = (next - total) - adjusted;
        total = next;
        simple += value;
    }
    let sum = total - compensation;
    if sum.is_nan() && simple.is_infinite() {
        simple
    } else {
        sum
    }
}

impl PartialEq for CopyRatioSegment {
    fn eq(&self, rhs: &Self) -> bool {
        self.interval == rhs.interval
            && self.numPoints == rhs.numPoints
            && equalDouble(self.meanLog2CopyRatio, rhs.meanLog2CopyRatio)
    }
}

impl Locatable for CopyRatioSegment {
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

impl fmt::Display for CopyRatioSegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "CopyRatioSegment{{interval={}, numPoints={}, meanLog2CopyRatio={}}}",
            self.interval,
            self.numPoints,
            double::toString(self.meanLog2CopyRatio)
        )
    }
}
