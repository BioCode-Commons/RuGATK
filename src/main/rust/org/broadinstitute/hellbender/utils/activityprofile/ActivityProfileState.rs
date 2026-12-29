//! One locus in an activity profile. Keep the original likelihood score separate
//! from the probability that is accumulated and smoothed by the profile.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::simple_interval::SimpleInterval;

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum Type {
    None,
    HighQualitySoftClips,
}

pub(crate) fn invalid(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}

#[derive(Clone, Debug)]
pub struct ActivityProfileState {
    loc: SimpleInterval,
    activeProb: f64,
    resultState: Type,
    resultValue: Option<f64>,
    originalActiveProb: f64,
}
impl ActivityProfileState {
    pub fn new(loc: SimpleInterval, activeProb: f64) -> HtsResult<Self> {
        if loc.size() != 1 {
            return Err(invalid(format!(
                "Location for an ActivityProfileState must have to size 1 bp but saw {loc}"
            )));
        }
        Ok(Self {
            loc,
            activeProb,
            resultState: Type::None,
            resultValue: None,
            originalActiveProb: 0.0,
        })
    }
    /// HaplotypeCaller supplies the average clip count as a boxed Double.
    pub fn withResult(
        loc: SimpleInterval,
        activeProb: f64,
        resultState: Type,
        resultValue: Option<f64>,
    ) -> HtsResult<Self> {
        let mut state = Self::new(loc, activeProb)?;
        if let Some(x) = resultValue.filter(|&x| x < 0.0) {
            let number = rupicard_jdk::java::lang::double::toString(x);
            return Err(invalid(format!(
                "Result value isn't null and its < 0, which is illegal: {number}"
            )));
        }
        state.resultState = resultState;
        state.resultValue = resultValue;
        Ok(state)
    }
    pub fn getLoc(&self) -> &SimpleInterval {
        &self.loc
    }
    pub fn getOffset(&self, start: &SimpleInterval) -> i32 {
        self.loc.getStart().wrapping_sub(start.getStart())
    }
    pub fn getResultState(&self) -> Type {
        self.resultState
    }
    pub fn getResultValue(&self) -> Option<f64> {
        self.resultValue
    }
    pub fn isActiveProb(&self) -> f64 {
        self.activeProb
    }
    pub fn setIsActiveProb(&mut self, p: f64) {
        self.activeProb = p
    }
    pub fn getOriginalActiveProb(&self) -> f64 {
        self.originalActiveProb
    }
    pub fn setOriginalActiveProb(&mut self, p: f64) {
        self.originalActiveProb = p
    }
    pub fn toString(&self, ) -> HtsResult<String> {
        let format_value =
            |x| -> HtsResult<String> { Ok(rupicard_jdk::java::lang::double::toString(x)) };
        let state = match self.resultState {
            Type::None => "NONE",
            Type::HighQualitySoftClips => "HIGH_QUALITY_SOFT_CLIPS",
        };
        let value = match self.resultValue {
            Some(p) => format_value(p)?,
            None => "null".to_owned(),
        };
        Ok(format!("ActivityProfileState{{loc={}, activeProb={}, resultState={state}, resultValue={value}}}",self.loc,format_value(self.activeProb)?))
    }
}
