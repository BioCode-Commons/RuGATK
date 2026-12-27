#![allow(non_snake_case)]
use crate::{
    copy_number_posterior_distribution::CopyNumberPosteriorDistribution as Posterior,
    integer_copy_number_state::IntegerCopyNumberState as State,
    simple_interval::{Locatable, SimpleInterval},
};
use std::fmt;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct IntervalCopyNumberGenotypingData {
    interval: SimpleInterval,
    copyNumberPosteriorDistribution: Posterior,
    baselineCopyNumberState: State,
}
impl IntervalCopyNumberGenotypingData {
    pub fn new(
        interval: SimpleInterval,
        copyNumberPosteriorDistribution: Posterior,
        baselineCopyNumberState: State,
    ) -> Self {
        Self {
            interval,
            copyNumberPosteriorDistribution,
            baselineCopyNumberState,
        }
    }
    pub fn getCopyNumberPosteriorDistribution(&self) -> &Posterior {
        &self.copyNumberPosteriorDistribution
    }
    pub fn getBaselineIntegerCopyNumberState(&self) -> State {
        self.baselineCopyNumberState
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
    pub fn hashCode(&self) -> i32 {
        self.interval
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.copyNumberPosteriorDistribution.hashCode())
            .wrapping_mul(31)
            .wrapping_add(self.baselineCopyNumberState.hashCode())
    }
    pub fn toString(&self) -> String {
        self.to_string()
    }
}
impl Locatable for IntervalCopyNumberGenotypingData {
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
impl fmt::Display for IntervalCopyNumberGenotypingData {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f,"IntervalCopyNumberGenotypingData{{interval={}, copyNumberPosteriorDistribution={}, baselineCopyNumberState={}}}",self.interval,self.copyNumberPosteriorDistribution,self.baselineCopyNumberState)
    }
}
