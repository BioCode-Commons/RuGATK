//! One locus in an activity profile. Keep the original likelihood score separate
//! from the probability that is accumulated and smoothed by the profile.
#![allow(non_snake_case)]
#[cfg(not(feature = "htsjdk-jni"))]
use crate::failure::{Failure, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
use crate::simple_interval::SimpleInterval;
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JString, JNIEnv};

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum Type {
    None,
    HighQualitySoftClips,
}

pub(crate) fn invalid(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}
#[cfg(feature = "htsjdk-jni")]
fn decimal(env: &mut JNIEnv, x: f64) -> HtsResult<String> {
    let s = env
        .call_static_method(
            "java/lang/Double",
            "toString",
            "(D)Ljava/lang/String;",
            &[x.into()],
        )?
        .l()?;
    let s = env.auto_local(JString::from(s));
    let text = env.get_string(&s)?.into();
    Ok(text)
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
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        loc: SimpleInterval,
        activeProb: f64,
        resultState: Type,
        resultValue: Option<f64>,
    ) -> HtsResult<Self> {
        let mut state = Self::new(loc, activeProb)?;
        if let Some(x) = resultValue.filter(|&x| x < 0.0) {
            #[cfg(feature = "htsjdk-jni")]
            let number = decimal(env, x)?;
            #[cfg(not(feature = "htsjdk-jni"))]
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
    pub fn toString(&self, #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv) -> HtsResult<String> {
        #[cfg(feature = "htsjdk-jni")]
        let mut format_value = |x| decimal(env, x);
        #[cfg(not(feature = "htsjdk-jni"))]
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
