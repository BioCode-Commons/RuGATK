//! GATKReportDataType.java. Column types come from the format in the
//! table header. In particular, a numeric-looking %s field stays a string.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::util::FormatUtil;
use rupicard_jdk::java::lang::{double, j_str::JStr};

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub(crate) enum GATKReportDataType {
    Null,
    Unknown,
    Boolean,
    Character,
    Decimal,
    Integer,
    String,
}

#[derive(Copy, Clone, Debug)]
pub(crate) enum Value<'a> {
    Boolean(bool),
    Character(u16),
    Decimal(f64),
    Integer(i64),
    String(&'a str),
}

impl std::fmt::Display for Value<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Boolean(b) => write!(f, "{b}"),
            Self::Character(c) => write!(f, "{}", char::from_u32((*c).into()).unwrap_or('?')),
            Self::Decimal(d) => f.write_str(&double::toString(*d)),
            Self::Integer(i) => write!(f, "{i}"),
            Self::String(s) => f.write_str(s),
        }
    }
}

impl GATKReportDataType {
    pub(crate) fn fromFormatString(format: &str) -> Self {
        // String.matches anchors both ends. Only Decimal allows characters
        // between '%' and the final conversion letter. Java's '.' excludes
        // the five line terminators below unless DOTALL is requested.
        match format {
            "Null" => Self::Null,
            "%b" | "%B" => Self::Boolean,
            "%c" | "%C" => Self::Character,
            "%d" | "%D" => Self::Integer,
            "%s" | "%S" => Self::String,
            s if s.starts_with('%')
                && s.ends_with(['e', 'E', 'f', 'F'])
                && !s.contains(['\n', '\r', '\u{85}', '\u{2028}', '\u{2029}']) =>
            {
                Self::Decimal
            }
            _ => Self::Unknown,
        }
    }

    pub(crate) fn fromObject(value: Value<'_>) -> Self {
        match value {
            Value::Boolean(_) => Self::Boolean,
            Value::Character(_) => Self::Character,
            Value::Decimal(_) => Self::Decimal,
            Value::Integer(_) => Self::Integer,
            Value::String(_) => Self::String,
        }
    }

    /// A file cell is always a non-null Java String. Preserve the first
    /// UTF-16 code unit for %c, including an unpaired high surrogate.
    pub(crate) fn Parse(self, text: &str) -> HtsResult<Value<'_>> {
        Ok(match self {
            Self::Decimal => Value::Decimal(
                double::parseDouble(&JStr::from(text)).map_err(|e| Failure(3, e.to_string()))?,
            ),
            Self::Integer => Value::Integer(FormatUtil::new().parseLong(text).map_err(|e| {
                Failure(3, format!("java.lang.NumberFormatException: {e}"))
            })?),
            Self::Boolean => Value::Boolean(text.eq_ignore_ascii_case("true")),
            Self::Character => Value::Character(text.encode_utf16().next().ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?),
            Self::String | Self::Unknown | Self::Null => Value::String(text),
        })
    }
}
