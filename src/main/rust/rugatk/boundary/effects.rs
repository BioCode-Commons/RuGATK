//! The effect log: ordered side effects that Java replays on real objects.
//!
//! Rust never writes output itself. Prints, logs, JVM-global changes and (from B2/B3 on)
//! record-sink operations are appended here and replayed by Java in order, with one call
//! per flush (service 0, op `REPLAY`). Replay stops at the first exception and reports the
//! index of the failing effect; effects after it are not applied.
//!
//! Encoding (one message):
//!
//! | section | kind | content |
//! |---|---|---|
//! | 0 | I32 | effect kinds, `family << 16 \| code` |
//! | 1 | I32 | int operand pool |
//! | 2 | I64 | long operand pool |
//! | 3 | F64 | double operand pool (raw bits) |
//! | 4 | STR | string operand pool |
//! | 5 | HANDLE | handle operand pool |
//! | 6 | BYTES | byte-array operand pool |
//!
//! Each effect consumes its operands from the pools in order; the kind defines how many of
//! each. Java dispatches family `N` to `Service<N>.effect(code, cursor)`. Families add kinds
//! with [`EffectKind::new`] and write operands with [`EffectWriter`], so record-sink
//! effects need no change here.

use super::wire::{Handle, MsgWriter, StrColumn};
use crate::java::lang::JStr::JStr;

/// An effect kind: family in the high 16 bits, family-defined code in the low 16 bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EffectKind(pub u32);

impl EffectKind {
    pub const fn new(family: u16, code: u16) -> EffectKind {
        EffectKind(((family as u32) << 16) | code as u32)
    }

    pub const fn family(self) -> u16 {
        (self.0 >> 16) as u16
    }

    pub const fn code(self) -> u16 {
        self.0 as u16
    }
}

/// A typed Java value passed as an operand (method arguments, format arguments).
#[derive(Clone, Debug, PartialEq)]
pub enum JValue {
    Null,
    Bool(bool),
    Byte(i8),
    Short(i16),
    Char(u16),
    Int(i32),
    Long(i64),
    /// Raw bits are preserved.
    Float(f32),
    /// Raw bits are preserved.
    Double(f64),
    Str(JStr),
    /// A retained Java object.
    Obj(Handle),
    /// `Enum.valueOf(class, name)`.
    Enum { class: JStr, name: JStr },
    /// The value of a public static field, for example `org.apache.logging.log4j.Level#INFO`.
    StaticField { class: JStr, field: JStr },
    /// The result of an earlier call in the same invocation vector (see `RuntimeService::invoke`).
    Result(i32),
    /// A Java array of `component` (a class name or primitive type name) with these elements.
    Array { component: JStr, elements: Vec<JValue> },
}

/// Operand tags of [`JValue`] (frozen).
pub mod value_tag {
    pub const NULL: i32 = 0;
    pub const BOOL: i32 = 1;
    pub const BYTE: i32 = 2;
    pub const SHORT: i32 = 3;
    pub const CHAR: i32 = 4;
    pub const INT: i32 = 5;
    pub const LONG: i32 = 6;
    pub const FLOAT: i32 = 7;
    pub const DOUBLE: i32 = 8;
    pub const STR: i32 = 9;
    pub const OBJ: i32 = 10;
    pub const ENUM: i32 = 11;
    pub const STATIC_FIELD: i32 = 12;
    pub const RESULT: i32 = 13;
    pub const ARRAY: i32 = 14;
}

/// One part of a [`Text`].
#[derive(Clone, Debug, PartialEq)]
pub enum TextPart {
    Lit(JStr),
    /// `new DecimalFormat(pattern).format(value)`.
    Decimal { pattern: JStr, value: f64 },
    /// `String.format(format, args)` (default locale at replay time, as stock).
    Format { format: JStr, args: Vec<JValue> },
    /// `String.valueOf(double)`.
    DoubleText(f64),
    /// `String.valueOf(float)`.
    FloatText(f32),
    /// `((TemporalAccessor) temporal)` formatted by `((DateTimeFormatter) formatter)`.
    DateTime { temporal: Handle, formatter: Handle },
    /// `String.valueOf(object)`.
    ObjText(Handle),
}

/// Part tags of [`TextPart`] (frozen).
pub mod text_tag {
    pub const LIT: i32 = 0;
    pub const DECIMAL: i32 = 1;
    pub const FORMAT: i32 = 2;
    pub const DOUBLE_TEXT: i32 = 3;
    pub const FLOAT_TEXT: i32 = 4;
    pub const DATE_TIME: i32 = 5;
    pub const OBJ_TEXT: i32 = 6;
}

/// Text rendered by Java at the sink: literals plus values the JVM formats (doubles, dates).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Text {
    pub parts: Vec<TextPart>,
}

impl Text {
    pub fn new() -> Text {
        Text::default()
    }

    pub fn lit(mut self, s: impl Into<JStr>) -> Text {
        self.parts.push(TextPart::Lit(s.into()));
        self
    }

    pub fn decimal(mut self, pattern: &str, value: f64) -> Text {
        self.parts.push(TextPart::Decimal {
            pattern: pattern.into(),
            value,
        });
        self
    }

    pub fn format(mut self, format: impl Into<JStr>, args: Vec<JValue>) -> Text {
        self.parts.push(TextPart::Format {
            format: format.into(),
            args,
        });
        self
    }

    pub fn double(mut self, value: f64) -> Text {
        self.parts.push(TextPart::DoubleText(value));
        self
    }

    pub fn date_time(mut self, temporal: Handle, formatter: Handle) -> Text {
        self.parts.push(TextPart::DateTime {
            temporal,
            formatter,
        });
        self
    }

    pub fn object(mut self, object: Handle) -> Text {
        self.parts.push(TextPart::ObjText(object));
        self
    }

    /// Appends the parts of another text.
    pub fn append(mut self, other: Text) -> Text {
        self.parts.extend(other.parts);
        self
    }

    pub fn part(mut self, part: TextPart) -> Text {
        self.parts.push(part);
        self
    }
}

impl From<JStr> for Text {
    fn from(s: JStr) -> Text {
        Text {
            parts: vec![TextPart::Lit(s)],
        }
    }
}

impl From<&JStr> for Text {
    fn from(s: &JStr) -> Text {
        Text::from(s.clone())
    }
}

impl From<&str> for Text {
    fn from(s: &str) -> Text {
        Text::from(JStr::from(s))
    }
}

impl From<String> for Text {
    fn from(s: String) -> Text {
        Text::from(JStr::from(s))
    }
}

/// The pending effects of a session.
#[derive(Debug, Default)]
pub struct EffectLog {
    kinds: Vec<i32>,
    ints: Vec<i32>,
    longs: Vec<i64>,
    doubles: Vec<f64>,
    strs: StrColumn,
    handles: Vec<Handle>,
    blob_data: Vec<u8>,
    blob_ends: Vec<usize>,
    /// Approximate operand bytes, for the size-based flush rule.
    bytes: usize,
}

impl EffectLog {
    pub fn new() -> EffectLog {
        EffectLog::default()
    }

    /// Number of pending effects.
    pub fn len(&self) -> usize {
        self.kinds.len()
    }

    pub fn is_empty(&self) -> bool {
        self.kinds.is_empty()
    }

    /// Approximate size of the pending operands in bytes.
    pub fn bytes(&self) -> usize {
        self.bytes
    }

    pub fn clear(&mut self) {
        self.kinds.clear();
        self.ints.clear();
        self.longs.clear();
        self.doubles.clear();
        self.strs.clear();
        self.handles.clear();
        self.blob_data.clear();
        self.blob_ends.clear();
        self.bytes = 0;
    }

    /// Appends an effect and returns the writer for its operands.
    pub fn push(&mut self, kind: EffectKind) -> EffectWriter<'_> {
        self.kinds.push(kind.0 as i32);
        self.bytes += 4;
        EffectWriter { log: self }
    }

    /// Writes the pending effects as one message.
    pub fn encode(&self, w: &mut MsgWriter<'_>) {
        w.i32s(&self.kinds);
        w.i32s(&self.ints);
        w.i64s(&self.longs);
        w.f64s(&self.doubles);
        w.strs(&self.strs);
        w.handles(&self.handles);
        let mut start = 0;
        let cells: Vec<&[u8]> = self
            .blob_ends
            .iter()
            .map(|&end| {
                let c = &self.blob_data[start..end];
                start = end;
                c
            })
            .collect();
        w.bytes(cells.iter().copied());
    }
}

/// Writes the operands of one effect.
pub struct EffectWriter<'a> {
    log: &'a mut EffectLog,
}

impl EffectWriter<'_> {
    pub fn int(&mut self, v: i32) -> &mut Self {
        self.log.ints.push(v);
        self.log.bytes += 4;
        self
    }

    pub fn bool(&mut self, v: bool) -> &mut Self {
        self.int(i32::from(v))
    }

    pub fn long(&mut self, v: i64) -> &mut Self {
        self.log.longs.push(v);
        self.log.bytes += 8;
        self
    }

    pub fn double(&mut self, v: f64) -> &mut Self {
        self.log.doubles.push(v);
        self.log.bytes += 8;
        self
    }

    pub fn str(&mut self, s: &JStr) -> &mut Self {
        self.log.strs.push(s);
        self.log.bytes += 5 + 2 * s.as_units().len();
        self
    }

    pub fn str_opt(&mut self, s: Option<&JStr>) -> &mut Self {
        match s {
            Some(s) => self.str(s),
            None => {
                self.log.strs.push_null();
                self.log.bytes += 5;
                self
            }
        }
    }

    pub fn rust_str(&mut self, s: &str) -> &mut Self {
        self.log.strs.push_str(s);
        self.log.bytes += 5 + 2 * s.len();
        self
    }

    pub fn handle(&mut self, h: Handle) -> &mut Self {
        self.log.handles.push(h);
        self.log.bytes += 4;
        self
    }

    pub fn bytes(&mut self, b: &[u8]) -> &mut Self {
        self.log.blob_data.extend_from_slice(b);
        self.log.blob_ends.push(self.log.blob_data.len());
        self.log.bytes += 4 + b.len();
        self
    }

    /// A typed value: tag, then its payload.
    pub fn value(&mut self, v: &JValue) -> &mut Self {
        use value_tag as t;
        match v {
            JValue::Null => self.int(t::NULL),
            JValue::Bool(b) => self.int(t::BOOL).bool(*b),
            JValue::Byte(b) => self.int(t::BYTE).int(i32::from(*b)),
            JValue::Short(s) => self.int(t::SHORT).int(i32::from(*s)),
            JValue::Char(c) => self.int(t::CHAR).int(i32::from(*c)),
            JValue::Int(i) => self.int(t::INT).int(*i),
            JValue::Long(l) => self.int(t::LONG).long(*l),
            JValue::Float(f) => self.int(t::FLOAT).int(f.to_bits() as i32),
            JValue::Double(d) => self.int(t::DOUBLE).double(*d),
            JValue::Str(s) => self.int(t::STR).str(s),
            JValue::Obj(h) => self.int(t::OBJ).handle(*h),
            JValue::Enum { class, name } => self.int(t::ENUM).str(class).str(name),
            JValue::StaticField { class, field } => self.int(t::STATIC_FIELD).str(class).str(field),
            JValue::Result(i) => self.int(t::RESULT).int(*i),
            JValue::Array {
                component,
                elements,
            } => {
                self.int(t::ARRAY).str(component).int(elements.len() as i32);
                for e in elements {
                    self.value(e);
                }
                self
            }
        }
    }

    /// A text: part count, then each part's tag and payload.
    pub fn text(&mut self, text: &Text) -> &mut Self {
        use text_tag as t;
        self.int(text.parts.len() as i32);
        for p in &text.parts {
            match p {
                TextPart::Lit(s) => {
                    self.int(t::LIT).str(s);
                }
                TextPart::Decimal { pattern, value } => {
                    self.int(t::DECIMAL).str(pattern).double(*value);
                }
                TextPart::Format { format, args } => {
                    self.int(t::FORMAT).str(format).int(args.len() as i32);
                    for a in args {
                        self.value(a);
                    }
                }
                TextPart::DoubleText(d) => {
                    self.int(t::DOUBLE_TEXT).double(*d);
                }
                TextPart::FloatText(f) => {
                    self.int(t::FLOAT_TEXT).int(f.to_bits() as i32);
                }
                TextPart::DateTime {
                    temporal,
                    formatter,
                } => {
                    self.int(t::DATE_TIME).handle(*temporal).handle(*formatter);
                }
                TextPart::ObjText(h) => {
                    self.int(t::OBJ_TEXT).handle(*h);
                }
            }
        }
        self
    }
}
