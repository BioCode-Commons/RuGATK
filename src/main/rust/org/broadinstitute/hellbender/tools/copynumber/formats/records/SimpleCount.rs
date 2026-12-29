//! A nonnegative count associated with a genomic interval.
#![allow(non_snake_case)]
use crate::simple_interval::{Locatable, SimpleInterval};
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
use std::{any::Any, fmt};

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct SimpleCount {
    interval: SimpleInterval,
    count: i32,
}

impl SimpleCount {
    pub fn new(interval: Option<SimpleInterval>, count: i32) -> HtsResult<Self> {
        let interval = interval.ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
        if count < 0 {
            return Err(illegalArgument(format!("Can't construct SimpleCount with negative count at {interval}.")));
        }
        Ok(Self { interval, count })
    }

    pub fn getInterval(&self) -> &SimpleInterval { &self.interval }
    pub fn getContig(&self) -> &str { self.interval.getContig() }
    pub fn getStart(&self) -> i32 { self.interval.getStart() }
    pub fn getEnd(&self) -> i32 { self.interval.getEnd() }
    pub fn getCount(&self) -> i32 { self.count }
    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other.and_then(|o| o.downcast_ref::<Self>()) == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        self.interval.hashCode().wrapping_mul(31).wrapping_add(self.count)
    }
    pub fn toString(&self) -> String { self.to_string() }
}

impl fmt::Display for SimpleCount {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SimpleCount{{interval={}, count={}}}", self.interval, self.count)
    }
}

impl Locatable for SimpleCount {
    fn getContig(&self) -> Option<&str> { Some(self.getContig()) }
    fn getStart(&self) -> i32 { self.getStart() }
    fn getEnd(&self) -> i32 { self.getEnd() }
    fn contains(&self, other: &SimpleInterval) -> bool { self.interval.contains(Some(other)) }
}

impl SimpleCount {
    pub fn fromNamedFeature(
        feature: &impl ruhtsjdk::htsjdk::tribble::NamedFeature,
    ) -> HtsResult<Self> {
        use rupicard_jdk::java::lang::{integer, j_str::JStr};
        let name = feature.getName().map(JStr::from);
        let count = integer::parseInt(name.as_ref()).map_err(|_| {
            illegalArgument(format!(
                "Error parsing name into integer for feature at {}:{}-{}.",
                feature.getContig().unwrap_or("null"), feature.getStart(), feature.getEnd()
            ))
        })?;
        let interval = SimpleInterval::new(
            feature.getContig(),
            feature.getStart(),
            feature.getEnd(),
        ).map_err(|e| illegalArgument(e.message))?;
        Self::new(Some(interval), count)
    }
}
