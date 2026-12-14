//! `java.lang.String` as a sequence of UTF-16 code units (minimal S0a interface).
//!
//! This file is the interface type the boundary needs: strings cross the transport losslessly
//! as Latin-1 or UTF-16 and arrive here. J1 replaces this file with its full clean-room
//! `JStr`, which keeps every signature below (it is a strict superset), so code written
//! against this file compiles unchanged after the swap.
//!
//! Indexes and lengths are Java `int`s (`i32`). Lone surrogates are kept.

use std::fmt;

/// A Java string: a sequence of UTF-16 code units.
#[derive(Clone, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct JStr {
    v: Vec<u16>,
}

/// A lone surrogate prevented conversion to a Rust `String`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LoneSurrogate {
    /// Index of the offending code unit.
    pub index: usize,
    pub unit: u16,
}

impl fmt::Display for LoneSurrogate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "lone surrogate U+{:04X} at index {}", self.unit, self.index)
    }
}

impl std::error::Error for LoneSurrogate {}

impl JStr {
    pub const fn new() -> Self {
        JStr { v: Vec::new() }
    }

    pub fn with_capacity(n: usize) -> Self {
        JStr {
            v: Vec::with_capacity(n),
        }
    }

    pub fn from_units(v: Vec<u16>) -> Self {
        JStr { v }
    }

    pub fn from_slice(v: &[u16]) -> Self {
        JStr { v: v.to_vec() }
    }

    pub fn as_units(&self) -> &[u16] {
        &self.v
    }

    pub fn into_units(self) -> Vec<u16> {
        self.v
    }

    /// Lossless conversion to a Rust `String`; fails on a lone surrogate.
    pub fn to_rust_string(&self) -> Result<String, LoneSurrogate> {
        let mut out = String::with_capacity(self.v.len());
        let mut index = 0;
        for r in char::decode_utf16(self.v.iter().copied()) {
            match r {
                Ok(c) => {
                    out.push(c);
                    index += c.len_utf16();
                }
                Err(e) => {
                    return Err(LoneSurrogate {
                        index,
                        unit: e.unpaired_surrogate(),
                    });
                }
            }
        }
        Ok(out)
    }

    /// Conversion to a Rust `String`, replacing lone surrogates with U+FFFD.
    pub fn to_string_lossy(&self) -> String {
        String::from_utf16_lossy(&self.v)
    }

    pub fn push_str(&mut self, s: &str) {
        self.v.extend(s.encode_utf16());
    }

    pub fn push_jstr(&mut self, s: &JStr) {
        self.v.extend_from_slice(&s.v);
    }

    pub fn push_unit(&mut self, c: u16) {
        self.v.push(c);
    }

    /// Whether every code unit is <= U+00FF (the JVM stores it Latin-1 coded).
    pub fn is_latin1(&self) -> bool {
        self.v.iter().all(|&c| c <= 0xFF)
    }

    #[inline]
    pub fn length(&self) -> i32 {
        self.v.len() as i32
    }

    #[inline]
    pub fn isEmpty(&self) -> bool {
        self.v.is_empty()
    }

    pub fn startsWith(&self, prefix: &JStr) -> bool {
        self.v.starts_with(&prefix.v)
    }

    pub fn endsWith(&self, suffix: &JStr) -> bool {
        self.v.ends_with(&suffix.v)
    }

    /// `equals(Object)`; `None` is a null argument.
    pub fn equals(&self, other: Option<&JStr>) -> bool {
        other.is_some_and(|o| o.v == self.v)
    }

    pub fn concat(&self, s: &JStr) -> JStr {
        let mut v = Vec::with_capacity(self.v.len() + s.v.len());
        v.extend_from_slice(&self.v);
        v.extend_from_slice(&s.v);
        JStr { v }
    }
}

impl From<&str> for JStr {
    fn from(s: &str) -> Self {
        JStr {
            v: s.encode_utf16().collect(),
        }
    }
}

impl From<String> for JStr {
    fn from(s: String) -> Self {
        JStr::from(s.as_str())
    }
}

impl From<&String> for JStr {
    fn from(s: &String) -> Self {
        JStr::from(s.as_str())
    }
}

impl From<Vec<u16>> for JStr {
    fn from(v: Vec<u16>) -> Self {
        JStr { v }
    }
}

impl From<&[u16]> for JStr {
    fn from(v: &[u16]) -> Self {
        JStr { v: v.to_vec() }
    }
}

impl TryFrom<&JStr> for String {
    type Error = LoneSurrogate;
    fn try_from(s: &JStr) -> Result<String, LoneSurrogate> {
        s.to_rust_string()
    }
}

impl PartialEq<str> for JStr {
    fn eq(&self, other: &str) -> bool {
        self.v.iter().copied().eq(other.encode_utf16())
    }
}

impl PartialEq<&str> for JStr {
    fn eq(&self, other: &&str) -> bool {
        self == *other
    }
}

/// Lossy display (lone surrogates shown as U+FFFD).
impl fmt::Display for JStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for r in char::decode_utf16(self.v.iter().copied()) {
            fmt::Write::write_char(f, r.unwrap_or('\u{FFFD}'))?;
        }
        Ok(())
    }
}

/// Debug shows a quoted string with lone surrogates as `\u{DXXX}`.
impl fmt::Debug for JStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("\"")?;
        for r in char::decode_utf16(self.v.iter().copied()) {
            match r {
                Ok(c) => write!(f, "{}", c.escape_debug())?,
                Err(e) => write!(f, "\\u{{{:04X}}}", e.unpaired_surrogate())?,
            }
        }
        f.write_str("\"")
    }
}
