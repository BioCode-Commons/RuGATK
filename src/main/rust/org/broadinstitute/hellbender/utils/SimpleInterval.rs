//! GATK 4.7.0.0's immutable 1-based, inclusive interval.
#![allow(non_snake_case)]

use crate::interval_utils::{locatableToString, trimIntervalToContig};
use std::{any::Any, error::Error, fmt};

/// Projection of the HTSJDK Locatable methods used by SimpleInterval.
/// Implementations provide their own string representation and containment test.
pub trait Locatable: fmt::Display {
    fn getContig(&self) -> Option<&str>;
    fn getStart(&self) -> i32;
    fn getEnd(&self) -> i32;
    fn contains(&self, other: &SimpleInterval) -> bool;
}

#[derive(Debug, Eq, PartialEq)]
pub struct IntervalError {
    pub class: &'static str,
    pub message: String,
    cause: Option<Box<IntervalError>>,
}

impl fmt::Display for IntervalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.class, self.message)
    }
}

impl Error for IntervalError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        self.cause.as_deref().map(|error| error as _)
    }
}

impl From<IntervalError> for String {
    fn from(error: IntervalError) -> Self {
        error.to_string()
    }
}

impl IntervalError {
    fn new(class: &'static str, message: impl Into<String>) -> Self {
        Self {
            class,
            message: message.into(),
            cause: None,
        }
    }
    pub(crate) fn invalid(message: impl Into<String>) -> Self {
        Self::new("java.lang.IllegalArgumentException", message)
    }
    pub(crate) fn null() -> Self {
        Self::invalid("Null object is not allowed here.")
    }
}

/// The BMP decimal blocks recognized by OpenJDK 17 Character.digit(char, 10).
/// Integer.parseInt visits UTF-16 code units, so supplementary digits are rejected.
const DECIMAL_ZEROES: &[u16] = &[
    0x0030, 0x0660, 0x06F0, 0x07C0, 0x0966, 0x09E6, 0x0A66, 0x0AE6, 0x0B66, 0x0BE6, 0x0C66, 0x0CE6,
    0x0D66, 0x0DE6, 0x0E50, 0x0ED0, 0x0F20, 0x1040, 0x1090, 0x17E0, 0x1810, 0x1946, 0x19D0, 0x1A80,
    0x1A90, 0x1B50, 0x1BB0, 0x1C40, 0x1C50, 0xA620, 0xA8D0, 0xA900, 0xA9D0, 0xA9F0, 0xAA50, 0xABF0,
    0xFF10,
];

fn decimal_digit(unit: u16) -> Option<i32> {
    let index = DECIMAL_ZEROES
        .partition_point(|&zero| zero <= unit)
        .checked_sub(1)?;
    let digit = unit - DECIMAL_ZEROES[index];
    (digit < 10).then_some(i32::from(digit))
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SimpleInterval {
    contig: String,
    start: i32,
    end: i32,
}

impl SimpleInterval {
    pub const CONTIG_SEPARATOR: char = ':';
    pub const START_END_SEPARATOR: char = '-';
    pub const END_OF_CONTIG: &str = "+";

    pub fn parsePositionThrowOnFailure(pos: Option<&str>) -> Result<i32, IntervalError> {
        let pos = pos.ok_or_else(|| {
            IntervalError::new(
                "java.lang.NullPointerException",
                r#"Cannot invoke "String.replaceAll(String, String)" because "pos" is null"#,
            )
        })?;
        let number = pos.replace(',', "");
        let error = || {
            IntervalError::new(
                "java.lang.NumberFormatException",
                format!("For input string: \"{number}\""),
            )
        };
        let digits = number.strip_prefix(['+', '-']).unwrap_or(&number);
        if digits.is_empty() {
            return Err(error());
        }
        // Accumulate negatively so -2147483648 is representable.
        let negative = digits
            .encode_utf16()
            .try_fold(0_i32, |result, unit| {
                result.checked_mul(10)?.checked_sub(decimal_digit(unit)?)
            })
            .ok_or_else(error)?;
        if number.starts_with('-') {
            Ok(negative)
        } else {
            negative.checked_neg().ok_or_else(error)
        }
    }

    pub fn parsePosition(pos: Option<&str>) -> Result<i32, IntervalError> {
        Self::parsePositionThrowOnFailure(pos).map_err(|cause| {
            if cause.class != "java.lang.NumberFormatException" {
                return cause;
            }
            IntervalError {
                class: "org.broadinstitute.hellbender.exceptions.UserException",
                message: format!(
                    "Problem parsing start/end value in interval string. Value was: {}",
                    pos.unwrap_or("null")
                ),
                cause: Some(Box::new(cause)),
            }
        })
    }

    /// SimpleInterval(String contig, int start, int end).
    pub fn new(contig: Option<&str>, start: i32, end: i32) -> Result<Self, IntervalError> {
        Self::validatePositions(contig, start, end)?;
        Ok(Self {
            contig: contig.unwrap().to_owned(),
            start,
            end,
        })
    }

    /// SimpleInterval(Locatable).
    pub fn from_locatable(locatable: Option<&dyn Locatable>) -> Result<Self, IntervalError> {
        let locatable = locatable.ok_or_else(IntervalError::null)?;
        Self::new(
            locatable.getContig(),
            locatable.getStart(),
            locatable.getEnd(),
        )
    }

    /// SimpleInterval(String str). This grammar is independent of CLI traversal intervals.
    pub fn parse(spec: Option<&str>) -> Result<Self, IntervalError> {
        let spec = spec.ok_or_else(IntervalError::null)?;
        if spec.is_empty() {
            return Err(IntervalError::invalid("str should not be empty"));
        }
        let Some((contig, bounds)) = spec.rsplit_once(Self::CONTIG_SEPARATOR) else {
            return Self::new(Some(spec), 1, i32::MAX);
        };
        let (start, end) = if let Some((start, end)) = bounds.split_once(Self::START_END_SEPARATOR)
        {
            (
                Self::parsePosition(Some(start))?,
                Self::parsePosition(Some(end))?,
            )
        } else if let Some(start) = bounds.strip_suffix(Self::END_OF_CONTIG) {
            (Self::parsePosition(Some(start))?, i32::MAX)
        } else {
            let start = Self::parsePosition(Some(bounds))?;
            (start, start)
        };
        Self::new(Some(contig), start, end)
    }

    pub fn validatePositions(
        contig: Option<&str>,
        start: i32,
        end: i32,
    ) -> Result<(), IntervalError> {
        if Self::isValid(contig, start, end) {
            Ok(())
        } else {
            Err(IntervalError::invalid(format!(
                "Invalid interval. Contig:{} start:{start} end:{end}",
                contig.unwrap_or("null")
            )))
        }
    }

    pub fn isValid(contig: Option<&str>, start: i32, end: i32) -> bool {
        contig.is_some() && start > 0 && end >= start
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other.and_then(|o| o.downcast_ref::<Self>()) == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        let contig_hash = self.contig.encode_utf16().fold(0_i32, |hash, unit| {
            hash.wrapping_mul(31).wrapping_add(i32::from(unit))
        });
        self.start
            .wrapping_mul(31)
            .wrapping_add(self.end)
            .wrapping_mul(31)
            .wrapping_add(contig_hash)
    }
    pub fn getContig(&self) -> &str {
        &self.contig
    }
    pub fn getStart(&self) -> i32 {
        self.start
    }
    pub fn getEnd(&self) -> i32 {
        self.end
    }
    pub fn getGA4GHStart(&self) -> i64 {
        i64::from(self.start - 1)
    }
    pub fn getGA4GHEnd(&self) -> i64 {
        i64::from(self.end)
    }
    pub fn size(&self) -> i32 {
        self.end - self.start + 1
    }
    pub fn toString(&self) -> String {
        self.to_string()
    }

    pub fn overlaps(&self, other: Option<&dyn Locatable>) -> bool {
        self.overlapsWithMargin(other, 0)
            .expect("zero is nonnegative")
    }

    pub fn overlapsWithMargin(
        &self,
        other: Option<&dyn Locatable>,
        margin: i32,
    ) -> Result<bool, IntervalError> {
        if margin < 0 {
            let other = other.map_or_else(|| "other is null".to_owned(), ToString::to_string);
            return Err(IntervalError::invalid(format!(
                "given margin is negative: {margin}\tfor this: {self}\tand that: {other}"
            )));
        }
        let Some(other) = other.filter(|other| other.getContig().is_some()) else {
            return Ok(false);
        };
        Ok(other.getContig() == Some(&self.contig)
            && self.start <= other.getEnd().wrapping_add(margin)
            && other.getStart().wrapping_sub(margin) <= self.end)
    }

    pub fn contains(&self, other: Option<&dyn Locatable>) -> bool {
        let Some(other) = other.filter(|other| other.getContig().is_some()) else {
            return false;
        };
        other.getContig() == Some(&self.contig)
            && self.start <= other.getStart()
            && self.end >= other.getEnd()
    }

    pub fn intersect(&self, that: Option<&dyn Locatable>) -> Result<Self, IntervalError> {
        let that = that
            .filter(|&that| self.overlaps(Some(that)))
            .ok_or_else(|| {
                IntervalError::invalid(format!(
                    "SimpleInterval::intersect(): The two intervals need to overlap {self} {}",
                    that.map_or_else(|| "null".to_owned(), ToString::to_string)
                ))
            })?;
        Self::new(
            Some(&self.contig),
            self.start.max(that.getStart()),
            self.end.min(that.getEnd()),
        )
    }

    pub fn subtract(&self, that: Option<&dyn Locatable>) -> Result<Self, IntervalError> {
        let that = that
            .filter(|&that| self.overlaps(Some(that)))
            .ok_or_else(|| {
                IntervalError::invalid(format!(
                    "SimpleIntervaL::subtract(): The two intervals need to overlap: {self}, {}",
                    that.map_or_else(|| "null".to_owned(), ToString::to_string)
                ))
            })?;
        if that.contains(self) {
            return Err(IntervalError::invalid(format!("SimpleIntervaL::subtract(): Interval to subtract {that} cannot contain starting interval {self}")));
        }
        // The original includes the touching endpoint in the returned interval.
        if self.start < that.getStart() {
            Self::new(Some(&self.contig), self.start, that.getStart())
        } else {
            Self::new(Some(&self.contig), that.getEnd(), self.end)
        }
    }

    pub fn mergeWithContiguous(&self, that: Option<&dyn Locatable>) -> Result<Self, IntervalError> {
        let that = that.ok_or_else(IntervalError::null)?;
        if !self.contiguous(Some(that))? {
            return Err(IntervalError::new(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("The two intervals need to be contiguous: {self} {that}"),
            ));
        }
        Self::new(
            Some(&self.contig),
            self.start.min(that.getStart()),
            self.end.max(that.getEnd()),
        )
    }

    pub fn spanWith(&self, other: Option<&dyn Locatable>) -> Result<Self, IntervalError> {
        let other = other.ok_or_else(IntervalError::null)?;
        if Some(&*self.contig) != other.getContig() {
            return Err(IntervalError::invalid(
                "Cannot get span for intervals on different contigs",
            ));
        }
        Self::new(
            Some(&self.contig),
            self.start.min(other.getStart()),
            self.end.max(other.getEnd()),
        )
    }

    pub fn contiguous(&self, that: Option<&dyn Locatable>) -> Result<bool, IntervalError> {
        let that = that.ok_or_else(IntervalError::null)?;
        Ok(that.getContig() == Some(&self.contig)
            && self.start <= that.getEnd().wrapping_add(1)
            && that.getStart() <= self.end.wrapping_add(1))
    }

    pub fn expandWithinContig(
        &self,
        padding: i32,
        contig_length: i32,
    ) -> Result<Option<Self>, IntervalError> {
        if padding < 0 {
            return Err(IntervalError::invalid("padding must be >= 0"));
        }
        trimIntervalToContig(
            Some(&self.contig),
            self.start.wrapping_sub(padding),
            self.end.wrapping_add(padding),
            contig_length,
        )
    }
}

impl fmt::Display for SimpleInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&locatableToString(Some(self)).expect("self is present"))
    }
}

impl Locatable for SimpleInterval {
    fn getContig(&self) -> Option<&str> {
        Some(&self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        self.contains(Some(other))
    }
}

/// Overload accepting SAMSequenceDictionary. Supply the result of the original
/// getSequence(contig) / getSequenceLength() lookup, including name aliases.
pub mod with_dictionary {
    use super::{IntervalError, SimpleInterval};
    pub type SequenceLengthLookup<'a> = dyn Fn(&str) -> Option<i32> + 'a;
    pub fn expandWithinContig(
        interval: &SimpleInterval,
        padding: i32,
        sequence_dictionary: Option<&SequenceLengthLookup<'_>>,
    ) -> Result<Option<SimpleInterval>, IntervalError> {
        let lookup = sequence_dictionary.ok_or_else(IntervalError::null)?;
        let length = lookup(interval.getContig()).ok_or_else(|| {
            IntervalError::invalid(format!(
                "Contig {} not found in provided dictionary",
                interval.getContig()
            ))
        })?;
        interval.expandWithinContig(padding, length)
    }
}

#[cfg(feature = "htsjdk-jni")]
mod java_interval {
    use super::{IntervalError, SimpleInterval};
    use crate::{
        java_stack_trace::{self, AtJavaSite, CallerScope, Site},
        reference_types::{exception_if, DetailedFailure, Failure, HtsResult},
    };
    use jni::{
        objects::{JObject, JString},
        JNIEnv,
    };

    fn site(method: &'static str, line: i32) -> Site {
        Site::new(
            "org.broadinstitute.hellbender.utils.SimpleInterval",
            method,
            "SimpleInterval.java",
            line,
        )
    }

    fn utils(method: &'static str, line: i32) -> Site {
        Site::new("org.broadinstitute.hellbender.utils.Utils", method, "Utils.java", line)
    }

    fn parsePositionThrowOnFailure(env: &mut JNIEnv, pos: &JObject) -> HtsResult<i32> {
        let comma = env.new_string(",")?;
        let empty = env.new_string("")?;
        let number = env
            .call_method(
                pos,
                "replaceAll",
                "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
                &[(&comma).into(), (&empty).into()],
            )?
            .l()?;
        Ok(env
            .call_static_method("java/lang/Integer", "parseInt", "(Ljava/lang/String;)I", &[(&number).into()])?
            .i()?)
    }

    fn parsePosition(env: &mut JNIEnv, pos: &JObject, line: i32) -> HtsResult<i32> {
        let error = match parsePositionThrowOnFailure(env, pos) {
            Ok(value) => return Ok(value),
            Err(error) => error,
        };
        let parse = [site("parsePositionThrowOnFailure", 142), site("parsePosition", 150)];
        let Some(cause) = exception_if(env, "java/lang/NumberFormatException")? else {
            return Err(error)
                .at_pending(env, parse[0])
                .at_pending(env, parse[1])
                .at_pending(env, site("<init>", line));
        };
        // The original (unstripped) position appears in the UserException;
        // the cause retains Integer.parseInt's actual JDK input and frames.
        let prefix = env.new_string("Problem parsing start/end value in interval string. Value was: ")?;
        let message = JString::from(
            env.call_method(prefix, "concat", "(Ljava/lang/String;)Ljava/lang/String;", &[pos.into()])?
                .l()?,
        );
        let text: String = env.get_string(&message)?.into();
        if !crate::main_program::printStackTraceOnUserExceptions(env)? {
            return Err(Failure(2, text));
        }
        java_stack_trace::add_frames(env, &cause, &parse)?;
        let wrapper = java_stack_trace::wrap_native_cause(
            env,
            &cause,
            &message,
            crate::user_exception::CLASS,
            site("parsePosition", 152),
        )?;
        let mut frames = vec![site("<init>", line)];
        frames.extend(CallerScope::frames());
        let rendered = java_stack_trace::diagnostic(env, wrapper, &frames);
        Err(DetailedFailure(2, text, Some(rendered.1)))
    }

    impl SimpleInterval {
        /// SimpleInterval(String) for callers holding the original Java String.
        /// All offsets are UTF-16 indices in that same object.
        pub fn parseJava(env: &mut JNIEnv, spec: Option<&JObject>) -> HtsResult<Self> {
            let Some(spec) = spec.filter(|s| !s.is_null()) else {
                return Err(Failure(3, IntervalError::null().to_string()).at_runtime(&[
                    utils("nonNull", 643),
                    utils("nonNull", 631),
                    site("<init>", 103),
                ]));
            };
            env.with_local_frame(32, |env| {
                if env.call_method(spec, "isEmpty", "()Z", &[])?.z()? {
                    return Err(Failure(3, IntervalError::invalid("str should not be empty").to_string())
                        .at_runtime(&[utils("validateArg", 798), site("<init>", 104)]));
                }
                let colon = env
                    .call_method(spec, "lastIndexOf", "(I)I", &[(Self::CONTIG_SEPARATOR as i32).into()])?
                    .i()?;
                let contig;
                let (name, start, end) = if colon == -1 {
                    (spec, 1, i32::MAX)
                } else {
                    contig = env
                        .call_method(spec, "substring", "(II)Ljava/lang/String;", &[0.into(), colon.into()])?
                        .l()?;
                    let dash = env
                        .call_method(
                            spec,
                            "indexOf",
                            "(II)I",
                            &[(Self::START_END_SEPARATOR as i32).into(), colon.into()],
                        )?
                        .i()?;
                    let (start, end) = if dash == -1 {
                        let suffix = env.new_string(Self::END_OF_CONTIG)?;
                        if env.call_method(spec, "endsWith", "(Ljava/lang/String;)Z", &[(&suffix).into()])?.z()? {
                            let length = env.call_method(spec, "length", "()I", &[])?.i()?;
                            let pos = env.call_method(
                                spec, "substring", "(II)Ljava/lang/String;",
                                &[(colon + 1).into(), (length - 1).into()],
                            )?.l()?;
                            (parsePosition(env, &pos, 120)?, i32::MAX)
                        } else {
                            let pos = env.call_method(
                                spec, "substring", "(I)Ljava/lang/String;", &[(colon + 1).into()],
                            )?.l()?;
                            let start = parsePosition(env, &pos, 123)?;
                            (start, start)
                        }
                    } else {
                        let first = env.call_method(
                            spec, "substring", "(II)Ljava/lang/String;", &[(colon + 1).into(), dash.into()],
                        )?.l()?;
                        let start = parsePosition(env, &first, 127)?;
                        let last = env.call_method(
                            spec, "substring", "(I)Ljava/lang/String;", &[(dash + 1).into()],
                        )?.l()?;
                        (start, parsePosition(env, &last, 128)?)
                    };
                    (&contig, start, end)
                };
                let name: &JString = name.into();
                let contig: String = env.get_string(name)?.into();
                Self::validatePositions(Some(&contig), start, end).map_err(|error| {
                    Failure(3, error.to_string()).at_runtime(&[
                        utils("validateArg", 804),
                        site("validatePositions", 60),
                        site("<init>", 132),
                    ])
                })?;
                Ok(Self { contig, start, end })
            })
        }
    }
}
