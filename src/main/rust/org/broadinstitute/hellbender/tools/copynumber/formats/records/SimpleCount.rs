//! A nonnegative count associated with a genomic interval.
#![allow(non_snake_case)]
use crate::simple_interval::{Locatable, SimpleInterval};
#[cfg(feature = "jvm-free")]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
#[cfg(feature = "htsjdk-jni")]
use crate::{
    feature_codec::illegal,
    instance_method::invoke,
    java_stack_trace::Site,
    reference_types::{exception_if, text, Failure, HtsResult},
};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
use std::{any::Any, fmt};

#[cfg(feature = "htsjdk-jni")]
fn constructor(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.copynumber.formats.records.SimpleCount",
        "<init>", "SimpleCount.java", line,
    )
}

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct SimpleCount {
    interval: SimpleInterval,
    count: i32,
}

impl SimpleCount {
    #[cfg(feature = "jvm-free")]
    pub fn new(interval: Option<SimpleInterval>, count: i32) -> HtsResult<Self> {
        let interval = interval.ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
        if count < 0 {
            return Err(illegalArgument(format!("Can't construct SimpleCount with negative count at {interval}.")));
        }
        Ok(Self { interval, count })
    }

    #[cfg(feature = "htsjdk-jni")]
    pub fn new(interval: Option<SimpleInterval>, count: i32) -> HtsResult<Self> {
        let interval = interval.ok_or_else(|| {
            illegal("Null object is not allowed here.").at_runtime(&[constructor(23)])
        })?;
        Self::checked(interval, count, 24)
    }

    #[cfg(feature = "htsjdk-jni")]
    fn checked(interval: SimpleInterval, count: i32, line: i32) -> HtsResult<Self> {
        if count < 0 {
            return Err(illegal(format!(
                "Can't construct SimpleCount with negative count at {interval}."
            )).at_runtime(&[
                Site::new("org.broadinstitute.hellbender.utils.Utils", "validateArg", "Utils.java", 798),
                Site::new("org.broadinstitute.hellbender.utils.param.ParamUtils", "isPositiveOrZero", "ParamUtils.java", 127),
                constructor(line),
            ]));
        }
        Ok(Self { interval, count })
    }

    #[cfg(feature = "htsjdk-jni")]
    pub fn fromNamedFeature(env: &mut JNIEnv, feature: &JObject) -> HtsResult<Self> {
        let name = invoke!(env, feature, "getName", "()Ljava/lang/String;", &[])?.l()?;
        // Integer.parseInt also handles null names and non-ASCII decimal digits.
        // The constructor replaces NumberFormatException without chaining it.
        let parsed = match env.call_static_method(
            "java/lang/Integer", "parseInt", "(Ljava/lang/String;)I", &[(&name).into()],
        ) {
            Ok(value) => Some(value.i()?),
            Err(error) => {
                if exception_if(env, "java/lang/NumberFormatException")?.is_none() {
                    return Err(error.into());
                }
                None
            }
        };
        let contig = text(env, feature, "getContig")?;
        let start = invoke!(env, feature, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, feature, "getEnd", "()I", &[])?.i()?;
        let Some(count) = parsed else {
            return Err(illegal(format!(
                "Error parsing name into integer for feature at {contig}:{start}-{end}."
            )).at_runtime(&[constructor(33)]));
        };
        let interval = SimpleInterval::new(Some(&contig), start, end)
            .map_err(|e| Failure(3, e.to_string()).at_runtime(&[constructor(30)]))?;
        Self::checked(interval, count, 31)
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

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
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
