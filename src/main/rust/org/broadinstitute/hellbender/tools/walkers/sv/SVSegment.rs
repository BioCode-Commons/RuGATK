//! A structural variant annotation segment and its ordering.
#![allow(non_snake_case)]
use crate::{
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type, simple_interval::SimpleInterval,
};
use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SVSegment {
    intervalSVType: Type,
    interval: SimpleInterval,
}
impl SVSegment {
    pub(crate) fn new(intervalSVType: Type, interval: SimpleInterval) -> Self {
        Self {
            intervalSVType,
            interval,
        }
    }
    pub(crate) fn getIntervalSVType(&self) -> Type {
        self.intervalSVType
    }
    pub(crate) fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub(crate) fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub(crate) fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub(crate) fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub(crate) fn compareTo(&self, that: &Self) -> Ordering {
        self.getContig()
            .encode_utf16()
            .cmp(that.getContig().encode_utf16())
            .then_with(|| self.getStart().cmp(&that.getStart()))
            .then_with(|| self.getEnd().cmp(&that.getEnd()))
            .then_with(|| (self.intervalSVType as u8).cmp(&(that.intervalSVType as u8)))
    }
}
