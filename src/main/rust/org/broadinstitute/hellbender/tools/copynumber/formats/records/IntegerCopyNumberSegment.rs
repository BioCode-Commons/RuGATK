#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::{doubleHash, equalDouble},
    failure::HtsResult,
    integer_copy_number_state::IntegerCopyNumberState as State,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;

#[derive(Clone, Debug)]
pub struct IntegerCopyNumberSegment {
    interval: SimpleInterval,
    callIntegerCopyNumberState: State,
    baselineIntegerCopyNumberState: State,
    numPoints: i32,
    qualitySomeCalled: f64,
    qualityAllCalled: f64,
    qualityStart: f64,
    qualityEnd: f64,
}
impl IntegerCopyNumberSegment {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        interval: SimpleInterval,
        callIntegerCopyNumberState: State,
        baselineIntegerCopyNumberState: State,
        numPoints: i32,
        qualitySomeCalled: f64,
        qualityAllCalled: f64,
        qualityStart: f64,
        qualityEnd: f64,
    ) -> HtsResult<Self> {
        if numPoints <= 0 {
            return Err(illegalArgument(
                "Number of points in the segment must be positive.",
            ));
        }
        for (quality, label) in [
            (qualitySomeCalled, "some points called"),
            (qualityAllCalled, "all points called"),
            (qualityStart, "segment start"),
            (qualityEnd, "segment end"),
        ] {
            if quality < 0.0 || quality.is_nan() {
                return Err(illegalArgument(format!(
                    "The phred-scaled quality of \"{label}\" must be non-negative."
                )));
            }
        }
        Ok(Self {
            interval,
            callIntegerCopyNumberState,
            baselineIntegerCopyNumberState,
            numPoints,
            qualitySomeCalled,
            qualityAllCalled,
            qualityStart,
            qualityEnd,
        })
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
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
    pub fn getCallIntegerCopyNumberState(&self) -> State {
        self.callIntegerCopyNumberState
    }
    pub fn getBaselineIntegerCopyNumberState(&self) -> State {
        self.baselineIntegerCopyNumberState
    }
    pub fn getNumPoints(&self) -> i32 {
        self.numPoints
    }
    pub fn getQualitySomeCalled(&self) -> f64 {
        self.qualitySomeCalled
    }
    pub fn getQualityAllCalled(&self) -> f64 {
        self.qualityAllCalled
    }
    pub fn getQualityStart(&self) -> f64 {
        self.qualityStart
    }
    pub fn getQualityEnd(&self) -> f64 {
        self.qualityEnd
    }
    pub fn hashCode(&self) -> i32 {
        [
            self.callIntegerCopyNumberState.hashCode(),
            self.baselineIntegerCopyNumberState.hashCode(),
            self.numPoints,
            doubleHash(self.qualitySomeCalled),
            doubleHash(self.qualityAllCalled),
            doubleHash(self.qualityStart),
            doubleHash(self.qualityEnd),
        ]
        .into_iter()
        .fold(self.interval.hashCode(), |h, x| {
            h.wrapping_mul(31).wrapping_add(x)
        })
    }
}
impl PartialEq for IntegerCopyNumberSegment {
    fn eq(&self, other: &Self) -> bool {
        self.numPoints == other.numPoints
            && equalDouble(self.qualitySomeCalled, other.qualitySomeCalled)
            && equalDouble(self.qualityAllCalled, other.qualityAllCalled)
            && equalDouble(self.qualityStart, other.qualityStart)
            && equalDouble(self.qualityEnd, other.qualityEnd)
            && self.interval == other.interval
            && self.callIntegerCopyNumberState == other.callIntegerCopyNumberState
            && self.baselineIntegerCopyNumberState == other.baselineIntegerCopyNumberState
    }
}
impl Eq for IntegerCopyNumberSegment {}
impl Locatable for IntegerCopyNumberSegment {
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
impl std::fmt::Display for IntegerCopyNumberSegment {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f,"IntegerCopyNumberSegment{{interval={}, callIntegerCopyNumberState={}, baselineIntegerCopyNumberState={}, numPoints={}, qualitySomeCalled={}, qualityAllCalled={}, qualityStart={}, qualityEnd={}}}",self.interval,self.callIntegerCopyNumberState,self.baselineIntegerCopyNumberState,self.numPoints,double::toString(self.qualitySomeCalled),double::toString(self.qualityAllCalled),double::toString(self.qualityStart),double::toString(self.qualityEnd))
    }
}
