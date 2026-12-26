#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::{
    fmt,
    hash::{Hash, Hasher},
};

#[derive(Clone, Debug)]
pub struct CopyRatio {
    interval: SimpleInterval,
    log2CopyRatioValue: f64,
}

impl CopyRatio {
    pub fn new(interval: SimpleInterval, log2CopyRatioValue: f64) -> HtsResult<Self> {
        if !log2CopyRatioValue.is_finite() {
            return Err(illegalArgument(
                "Non-finite log2 copy ratio is not allowed.",
            ));
        }
        Ok(Self {
            interval,
            log2CopyRatioValue,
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
    pub fn getLog2CopyRatioValue(&self) -> f64 {
        self.log2CopyRatioValue
    }
    pub fn getMidpoint(&self) -> HtsResult<SimpleInterval> {
        let midpoint = self.getStart().wrapping_add(self.getEnd()) / 2;
        SimpleInterval::new(Some(self.getContig()), midpoint, midpoint).map_err(illegalArgument)
    }

    pub fn hashCode(&self) -> i32 {
        self.interval
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(doubleHash(self.log2CopyRatioValue))
    }
}

pub(crate) fn doubleHash(value: f64) -> i32 {
    let bits = if value.is_nan() {
        f64::NAN.to_bits()
    } else {
        value.to_bits()
    };
    (bits ^ (bits >> 32)) as i32
}

pub(crate) fn equalDouble(x: f64, y: f64) -> bool {
    x.to_bits() == y.to_bits() || x.is_nan() && y.is_nan()
}

impl PartialEq for CopyRatio {
    fn eq(&self, rhs: &Self) -> bool {
        self.interval == rhs.interval
            && equalDouble(self.log2CopyRatioValue, rhs.log2CopyRatioValue)
    }
}
impl Eq for CopyRatio {}
impl Hash for CopyRatio {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.interval.hash(state);
        self.log2CopyRatioValue.to_bits().hash(state);
    }
}
impl Locatable for CopyRatio {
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

impl ruhtsjdk::htsjdk::samtools::util::Locatable for CopyRatio {
    fn getContig(&self) -> Option<&str> {
        Some(self.getContig())
    }
    fn getStart(&self) -> i32 {
        self.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getEnd()
    }
}

impl fmt::Display for CopyRatio {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "CopyRatio{{interval={}, log2CopyRatioValue={}}}",
            self.interval,
            double::toString(self.log2CopyRatioValue)
        )
    }
}
