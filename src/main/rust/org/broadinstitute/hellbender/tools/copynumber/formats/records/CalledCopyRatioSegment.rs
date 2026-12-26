#![allow(non_snake_case)]
use crate::{
    copy_ratio_segment::CopyRatioSegment,
    simple_interval::{Locatable, SimpleInterval},
};
use rupicard_jdk::java::lang::double;
use std::{fmt, ops::Deref};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Call {
    AMPLIFICATION,
    DELETION,
    NEUTRAL,
}

impl Call {
    pub fn getOutputString(self) -> &'static str {
        match self {
            Self::AMPLIFICATION => "+",
            Self::DELETION => "-",
            Self::NEUTRAL => "0",
        }
    }

    pub(crate) fn fromOutputString(value: &str) -> Option<Self> {
        [Self::AMPLIFICATION, Self::DELETION, Self::NEUTRAL]
            .into_iter()
            .find(|c| c.getOutputString() == value)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalledCopyRatioSegment {
    segment: CopyRatioSegment,
    call: Call,
}

impl CalledCopyRatioSegment {
    pub fn new(segment: CopyRatioSegment, call: Call) -> Self {
        Self { segment, call }
    }
    pub fn getCall(&self) -> Call {
        self.call
    }
}

impl Deref for CalledCopyRatioSegment {
    type Target = CopyRatioSegment;
    fn deref(&self) -> &Self::Target {
        &self.segment
    }
}

impl Locatable for CalledCopyRatioSegment {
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

impl fmt::Display for CalledCopyRatioSegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "CalledCopyRatioSegment{{interval={}, numPoints={}, meanLog2CopyRatio={}, call={:?}}}",
            self.getInterval(),
            self.getNumPoints(),
            double::toString(self.getMeanLog2CopyRatio()),
            self.call
        )
    }
}
