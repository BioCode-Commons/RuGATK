//! Message format of the boundary transport (frozen at gate G1; docs/BOUNDARY.md).
//!
//! Every request and response is one message. All integers are little-endian.
//!
//! ```text
//! message  = header section*
//! header   = u32 magic "RGK1" | u32 total length in bytes | u32 section count | u32 tag
//! section  = u8 kind | u8 flags | u16 0 | u32 count | u64 payload length | payload | pad to 8
//! ```
//!
//! A section is one column of `count` values. Fixed-width kinds hold `count` values back to
//! back. Variable-width kinds hold `count + 1` u32 offsets into a data area:
//! - `BYTES`: offsets, pad to 8, data.
//! - `STR`: offsets, then `count` coder bytes (Latin-1, UTF-16LE or null), pad to 8, data.
//!   A Java string crosses losslessly: Latin-1 when every char is <= U+00FF, otherwise its
//!   UTF-16 code units, lone surrogates included.
//! - `MSG`: one nested message (count 1), for example an exception token table.
//!
//! The tag is op-defined (for example the index of the failing effect of a replay).
//! Readers validate kinds and bounds and report a [`WireError`], which is always a
//! boundary bug and ends the run with the internal-error exit.

use crate::java::lang::JStr::JStr;
use std::fmt;

/// `b"RGK1"` read as a little-endian u32.
pub const MAGIC: u32 = u32::from_le_bytes(*b"RGK1");
pub const HEADER_LEN: usize = 16;
pub const SECTION_HEADER_LEN: usize = 16;

/// Section kinds. Values are part of the frozen protocol.
pub mod kind {
    pub const BOOL: u8 = 1;
    pub const I8: u8 = 2;
    pub const I16: u8 = 3;
    pub const I32: u8 = 4;
    pub const I64: u8 = 5;
    /// `float` as raw IEEE bits (`floatToRawIntBits`).
    pub const F32: u8 = 6;
    /// `double` as raw IEEE bits (`doubleToRawLongBits`).
    pub const F64: u8 = 7;
    /// Java `char` (UTF-16 code unit).
    pub const CHAR: u8 = 8;
    /// Handle of a Java object (i32; 0 is null). See [`super::Handle`].
    pub const HANDLE: u8 = 9;
    pub const BYTES: u8 = 16;
    pub const STR: u8 = 17;
    pub const MSG: u8 = 18;

    /// Width in bytes of a fixed-width kind, or 0 for a variable-width kind.
    pub const fn width(kind: u8) -> usize {
        match kind {
            BOOL | I8 => 1,
            I16 | CHAR => 2,
            I32 | F32 | HANDLE => 4,
            I64 | F64 => 8,
            _ => 0,
        }
    }

    pub const fn name(kind: u8) -> &'static str {
        match kind {
            BOOL => "BOOL",
            I8 => "I8",
            I16 => "I16",
            I32 => "I32",
            I64 => "I64",
            F32 => "F32",
            F64 => "F64",
            CHAR => "CHAR",
            HANDLE => "HANDLE",
            BYTES => "BYTES",
            STR => "STR",
            MSG => "MSG",
            _ => "?",
        }
    }
}

/// Coder byte of a `STR` cell.
pub mod coder {
    pub const LATIN1: u8 = 0;
    pub const UTF16: u8 = 1;
    pub const NULL: u8 = 2;
}

/// A Java object retained in the JVM's handle table. 0 is null.
///
/// Handles are allocated by Java and stay valid until released (`Session::release`) or the
/// end of the run. Values below [`Handle::FIRST`] are reserved ids (for example the standard
/// streams in effects) and never name a table entry.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Handle(pub i32);

impl Handle {
    pub const NULL: Handle = Handle(0);
    /// Smallest value of an allocated handle (generation 1, index 0).
    pub const FIRST: i32 = 1 << 24;

    pub fn is_null(self) -> bool {
        self.0 == 0
    }
}

/// A malformed message: always a boundary bug.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WireError(pub String);

impl fmt::Display for WireError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "malformed boundary message: {}", self.0)
    }
}

impl std::error::Error for WireError {}

fn err<T>(msg: impl Into<String>) -> Result<T, WireError> {
    Err(WireError(msg.into()))
}

fn pad8(n: usize) -> usize {
    (n + 7) & !7
}

// ------------------------------------------------------------------------------------------
// Writing
// ------------------------------------------------------------------------------------------

/// Writes one message into a byte vector (usually the channel's request buffer).
pub struct MsgWriter<'b> {
    buf: &'b mut Vec<u8>,
    start: usize,
    sections: u32,
}

impl<'b> MsgWriter<'b> {
    /// Starts a message at the end of `buf`.
    pub fn new(buf: &'b mut Vec<u8>) -> Self {
        let start = buf.len();
        buf.extend_from_slice(&MAGIC.to_le_bytes());
        buf.extend_from_slice(&[0u8; 12]);
        MsgWriter {
            buf,
            start,
            sections: 0,
        }
    }

    pub fn set_tag(&mut self, tag: u32) {
        let at = self.start + 12;
        self.buf[at..at + 4].copy_from_slice(&tag.to_le_bytes());
    }

    /// Number of sections written so far.
    pub fn sections(&self) -> u32 {
        self.sections
    }

    fn section_header(&mut self, kind: u8, count: usize, len: usize) {
        let count = u32::try_from(count).expect("section count fits in u32");
        self.buf.push(kind);
        self.buf.extend_from_slice(&[0u8; 3]);
        self.buf.extend_from_slice(&count.to_le_bytes());
        self.buf.extend_from_slice(&(len as u64).to_le_bytes());
        self.sections += 1;
    }

    fn pad(&mut self) {
        let rel = self.buf.len() - self.start;
        self.buf.resize(self.start + pad8(rel), 0);
    }

    pub fn bools(&mut self, v: &[bool]) {
        self.section_header(kind::BOOL, v.len(), v.len());
        self.buf.extend(v.iter().map(|&b| u8::from(b)));
        self.pad();
    }

    pub fn i8s(&mut self, v: &[i8]) {
        self.section_header(kind::I8, v.len(), v.len());
        self.buf.extend(v.iter().map(|&b| b as u8));
        self.pad();
    }

    pub fn i16s(&mut self, v: &[i16]) {
        self.section_header(kind::I16, v.len(), v.len() * 2);
        for x in v {
            self.buf.extend_from_slice(&x.to_le_bytes());
        }
        self.pad();
    }

    pub fn chars(&mut self, v: &[u16]) {
        self.section_header(kind::CHAR, v.len(), v.len() * 2);
        for x in v {
            self.buf.extend_from_slice(&x.to_le_bytes());
        }
        self.pad();
    }

    pub fn i32s(&mut self, v: &[i32]) {
        self.section_header(kind::I32, v.len(), v.len() * 4);
        for x in v {
            self.buf.extend_from_slice(&x.to_le_bytes());
        }
        self.pad();
    }

    pub fn handles(&mut self, v: &[Handle]) {
        self.section_header(kind::HANDLE, v.len(), v.len() * 4);
        for x in v {
            self.buf.extend_from_slice(&x.0.to_le_bytes());
        }
        self.pad();
    }

    pub fn i64s(&mut self, v: &[i64]) {
        self.section_header(kind::I64, v.len(), v.len() * 8);
        for x in v {
            self.buf.extend_from_slice(&x.to_le_bytes());
        }
        self.pad();
    }

    /// Writes `float` values as raw bits.
    pub fn f32s(&mut self, v: &[f32]) {
        self.section_header(kind::F32, v.len(), v.len() * 4);
        for x in v {
            self.buf.extend_from_slice(&x.to_bits().to_le_bytes());
        }
        self.pad();
    }

    /// Writes `double` values as raw bits.
    pub fn f64s(&mut self, v: &[f64]) {
        self.section_header(kind::F64, v.len(), v.len() * 8);
        for x in v {
            self.buf.extend_from_slice(&x.to_bits().to_le_bytes());
        }
        self.pad();
    }

    /// Writes a variable-width bytes column.
    pub fn bytes<'a, I>(&mut self, cells: I)
    where
        I: IntoIterator<Item = &'a [u8]>,
        I::IntoIter: ExactSizeIterator + Clone,
    {
        let cells = cells.into_iter();
        let n = cells.len();
        let data_len: usize = cells.clone().map(<[u8]>::len).sum();
        let head = pad8(4 * (n + 1));
        self.section_header(kind::BYTES, n, head + data_len);
        let mut off = 0u32;
        self.buf.extend_from_slice(&off.to_le_bytes());
        for c in cells.clone() {
            off += u32::try_from(c.len()).expect("cell fits in u32");
            self.buf.extend_from_slice(&off.to_le_bytes());
        }
        self.pad();
        for c in cells {
            self.buf.extend_from_slice(c);
        }
        self.pad();
    }

    /// Writes a prepared string column.
    pub fn strs(&mut self, col: &StrColumn) {
        let n = col.coders.len();
        let head = pad8(4 * (n + 1) + n);
        self.section_header(kind::STR, n, head + col.data.len());
        for off in &col.offsets {
            self.buf.extend_from_slice(&off.to_le_bytes());
        }
        self.buf.extend_from_slice(&col.coders);
        self.pad();
        self.buf.extend_from_slice(&col.data);
        self.pad();
    }

    /// Writes a nested message (for example an exception token table).
    pub fn msg(&mut self, nested: &[u8]) {
        self.section_header(kind::MSG, 1, nested.len());
        self.buf.extend_from_slice(nested);
        self.pad();
    }

    /// Patches the header and returns the message length.
    pub fn finish(self) -> usize {
        let len = self.buf.len() - self.start;
        let total = u32::try_from(len).expect("message fits in u32");
        let at = self.start + 4;
        self.buf[at..at + 4].copy_from_slice(&total.to_le_bytes());
        self.buf[at + 4..at + 8].copy_from_slice(&self.sections.to_le_bytes());
        len
    }
}

/// A string column under construction: offsets, coders and data.
#[derive(Clone, Debug)]
pub struct StrColumn {
    offsets: Vec<u32>,
    coders: Vec<u8>,
    data: Vec<u8>,
}

impl Default for StrColumn {
    fn default() -> Self {
        StrColumn::new()
    }
}

impl StrColumn {
    pub fn new() -> Self {
        StrColumn {
            offsets: vec![0],
            coders: Vec::new(),
            data: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.coders.len()
    }

    pub fn is_empty(&self) -> bool {
        self.coders.is_empty()
    }

    pub fn clear(&mut self) {
        self.offsets.truncate(1);
        self.coders.clear();
        self.data.clear();
    }

    fn close(&mut self, coder: u8) {
        self.coders.push(coder);
        self.offsets
            .push(u32::try_from(self.data.len()).expect("string column fits in u32"));
    }

    pub fn push_null(&mut self) {
        self.close(coder::NULL);
    }

    /// Appends a Java string from its UTF-16 code units.
    pub fn push_units(&mut self, units: &[u16]) {
        if units.iter().all(|&c| c <= 0xFF) {
            self.data.extend(units.iter().map(|&c| c as u8));
            self.close(coder::LATIN1);
        } else {
            for &c in units {
                self.data.extend_from_slice(&c.to_le_bytes());
            }
            self.close(coder::UTF16);
        }
    }

    pub fn push(&mut self, s: &JStr) {
        self.push_units(s.as_units());
    }

    pub fn push_opt(&mut self, s: Option<&JStr>) {
        match s {
            Some(s) => self.push(s),
            None => self.push_null(),
        }
    }

    /// Appends a Rust string as the Java string with the same code points.
    pub fn push_str(&mut self, s: &str) {
        if s.chars().all(|c| (c as u32) <= 0xFF) {
            self.data.extend(s.chars().map(|c| c as u8));
            self.close(coder::LATIN1);
        } else {
            for u in s.encode_utf16() {
                self.data.extend_from_slice(&u.to_le_bytes());
            }
            self.close(coder::UTF16);
        }
    }

    /// Appends a cell given as its coder and raw bytes (Latin-1 or UTF-16LE).
    pub fn push_raw(&mut self, cell: JStrRef<'_>) {
        match cell {
            JStrRef::Latin1(b) => {
                self.data.extend_from_slice(b);
                self.close(coder::LATIN1);
            }
            JStrRef::Utf16(b) => {
                self.data.extend_from_slice(b);
                self.close(coder::UTF16);
            }
        }
    }
}

// ------------------------------------------------------------------------------------------
// Reading
// ------------------------------------------------------------------------------------------

/// One section of a parsed message.
#[derive(Clone, Copy, Debug)]
pub struct Section<'a> {
    pub kind: u8,
    pub flags: u8,
    pub count: usize,
    pub data: &'a [u8],
}

/// A parsed message borrowing its bytes.
#[derive(Clone, Debug)]
pub struct Msg<'a> {
    pub bytes: &'a [u8],
    pub tag: u32,
    sections: Vec<Section<'a>>,
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

fn u64_at(b: &[u8], at: usize) -> u64 {
    let mut x = [0u8; 8];
    x.copy_from_slice(&b[at..at + 8]);
    u64::from_le_bytes(x)
}

impl<'a> Msg<'a> {
    /// Parses and validates the framing of a message (not the column contents).
    pub fn parse(bytes: &'a [u8]) -> Result<Msg<'a>, WireError> {
        if bytes.len() < HEADER_LEN {
            return err(format!("{} bytes is shorter than a header", bytes.len()));
        }
        if u32_at(bytes, 0) != MAGIC {
            return err(format!("bad magic {:#010x}", u32_at(bytes, 0)));
        }
        let total = u32_at(bytes, 4) as usize;
        if total < HEADER_LEN || total > bytes.len() {
            return err(format!(
                "length {total} outside the {} available bytes",
                bytes.len()
            ));
        }
        let bytes = &bytes[..total];
        let n = u32_at(bytes, 8) as usize;
        let tag = u32_at(bytes, 12);
        // The count is untrusted: never reserve more sections than the bytes can hold.
        let mut sections = Vec::with_capacity(n.min((total - HEADER_LEN) / SECTION_HEADER_LEN));
        let mut at = HEADER_LEN;
        for i in 0..n {
            if at + SECTION_HEADER_LEN > total {
                return err(format!("section {i} header past the end"));
            }
            let kind = bytes[at];
            let flags = bytes[at + 1];
            let count = u32_at(bytes, at + 4) as usize;
            let len = u64_at(bytes, at + 8) as usize;
            let start = at + SECTION_HEADER_LEN;
            let end = start
                .checked_add(len)
                .filter(|&e| e <= total)
                .ok_or_else(|| WireError(format!("section {i} payload past the end")))?;
            let width = kind::width(kind);
            if width > 0 && len != width * count {
                return err(format!(
                    "section {i} ({}) has {len} bytes for {count} values",
                    kind::name(kind)
                ));
            }
            if width == 0 && !matches!(kind, kind::BYTES | kind::STR | kind::MSG) {
                return err(format!("section {i} has unknown kind {kind}"));
            }
            sections.push(Section {
                kind,
                flags,
                count,
                data: &bytes[start..end],
            });
            at = pad8(end);
        }
        if at < total {
            return err(format!("{} trailing bytes", total - at));
        }
        Ok(Msg {
            bytes,
            tag,
            sections,
        })
    }

    pub fn len(&self) -> usize {
        self.sections.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sections.is_empty()
    }

    pub fn section(&self, i: usize) -> Result<Section<'a>, WireError> {
        self.sections
            .get(i)
            .copied()
            .ok_or_else(|| WireError(format!("no section {i} (message has {})", self.len())))
    }

    fn typed(&self, i: usize, want: u8) -> Result<Section<'a>, WireError> {
        let s = self.section(i)?;
        if s.kind != want {
            return err(format!(
                "section {i} is {}, expected {}",
                kind::name(s.kind),
                kind::name(want)
            ));
        }
        Ok(s)
    }

    pub fn bools(&self, i: usize) -> Result<Fixed<'a, bool>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::BOOL)?))
    }

    pub fn i8s(&self, i: usize) -> Result<Fixed<'a, i8>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::I8)?))
    }

    pub fn i16s(&self, i: usize) -> Result<Fixed<'a, i16>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::I16)?))
    }

    pub fn chars(&self, i: usize) -> Result<Fixed<'a, u16>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::CHAR)?))
    }

    pub fn i32s(&self, i: usize) -> Result<Fixed<'a, i32>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::I32)?))
    }

    pub fn handles(&self, i: usize) -> Result<Fixed<'a, Handle>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::HANDLE)?))
    }

    pub fn i64s(&self, i: usize) -> Result<Fixed<'a, i64>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::I64)?))
    }

    pub fn f32s(&self, i: usize) -> Result<Fixed<'a, f32>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::F32)?))
    }

    pub fn f64s(&self, i: usize) -> Result<Fixed<'a, f64>, WireError> {
        Ok(Fixed::new(self.typed(i, kind::F64)?))
    }

    pub fn bytes_col(&self, i: usize) -> Result<BytesCol<'a>, WireError> {
        BytesCol::new(self.typed(i, kind::BYTES)?, i)
    }

    pub fn strs(&self, i: usize) -> Result<StrCol<'a>, WireError> {
        StrCol::new(self.typed(i, kind::STR)?, i)
    }

    pub fn nested(&self, i: usize) -> Result<Msg<'a>, WireError> {
        let s = self.typed(i, kind::MSG)?;
        Msg::parse(s.data)
    }
}

/// A value type of a fixed-width column.
pub trait FixedValue: Copy {
    const WIDTH: usize;
    fn read(b: &[u8]) -> Self;
}

macro_rules! fixed_le {
    ($t:ty, $w:expr) => {
        impl FixedValue for $t {
            const WIDTH: usize = $w;
            fn read(b: &[u8]) -> Self {
                let mut x = [0u8; $w];
                x.copy_from_slice(&b[..$w]);
                <$t>::from_le_bytes(x)
            }
        }
    };
}
fixed_le!(i8, 1);
fixed_le!(i16, 2);
fixed_le!(u16, 2);
fixed_le!(i32, 4);
fixed_le!(i64, 8);

impl FixedValue for bool {
    const WIDTH: usize = 1;
    fn read(b: &[u8]) -> Self {
        b[0] != 0
    }
}

impl FixedValue for f32 {
    const WIDTH: usize = 4;
    fn read(b: &[u8]) -> Self {
        f32::from_bits(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }
}

impl FixedValue for f64 {
    const WIDTH: usize = 8;
    fn read(b: &[u8]) -> Self {
        let mut x = [0u8; 8];
        x.copy_from_slice(&b[..8]);
        f64::from_bits(u64::from_le_bytes(x))
    }
}

impl FixedValue for Handle {
    const WIDTH: usize = 4;
    fn read(b: &[u8]) -> Self {
        Handle(i32::read(b))
    }
}

/// A fixed-width column view.
#[derive(Clone, Copy, Debug)]
pub struct Fixed<'a, T> {
    data: &'a [u8],
    n: usize,
    _t: std::marker::PhantomData<T>,
}

impl<'a, T: FixedValue> Fixed<'a, T> {
    fn new(s: Section<'a>) -> Self {
        Fixed {
            data: s.data,
            n: s.count,
            _t: std::marker::PhantomData,
        }
    }

    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Value `i`; panics when out of range, like a slice index.
    pub fn get(&self, i: usize) -> T {
        assert!(i < self.n, "column index {i} out of range {}", self.n);
        T::read(&self.data[i * T::WIDTH..])
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = T> + 'a {
        let data = self.data;
        (0..self.n).map(move |i| T::read(&data[i * T::WIDTH..]))
    }

    pub fn to_vec(&self) -> Vec<T> {
        self.iter().collect()
    }
}

fn offsets(s: Section<'_>, i: usize, extra: usize) -> Result<(usize, usize), WireError> {
    // Returns (start of data, data length) after validating the offsets array.
    let n = s.count;
    let head = pad8(4 * (n + 1) + extra);
    if head > s.data.len() {
        return err(format!("section {i} offsets past its payload"));
    }
    let data_len = s.data.len() - head;
    let mut prev = 0;
    for k in 0..=n {
        let off = u32_at(s.data, 4 * k) as usize;
        if (k == 0 && off != 0) || off < prev || off > data_len {
            return err(format!("section {i} offset {k} is out of order or range"));
        }
        prev = off;
    }
    Ok((head, data_len))
}

/// A variable-width bytes column view.
#[derive(Clone, Copy, Debug)]
pub struct BytesCol<'a> {
    s: Section<'a>,
    data: &'a [u8],
}

impl<'a> BytesCol<'a> {
    fn new(s: Section<'a>, i: usize) -> Result<Self, WireError> {
        let (head, len) = offsets(s, i, 0)?;
        Ok(BytesCol {
            s,
            data: &s.data[head..head + len],
        })
    }

    pub fn len(&self) -> usize {
        self.s.count
    }

    pub fn is_empty(&self) -> bool {
        self.s.count == 0
    }

    pub fn get(&self, i: usize) -> &'a [u8] {
        assert!(i < self.s.count, "column index {i} out of range");
        let a = u32_at(self.s.data, 4 * i) as usize;
        let b = u32_at(self.s.data, 4 * i + 4) as usize;
        &self.data[a..b]
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &'a [u8]> + '_ {
        (0..self.len()).map(move |i| self.get(i))
    }
}

/// A Java string as it crossed the boundary: Latin-1 bytes or UTF-16LE bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JStrRef<'a> {
    Latin1(&'a [u8]),
    Utf16(&'a [u8]),
}

impl JStrRef<'_> {
    /// Length in UTF-16 code units (Java `length()`).
    pub fn len(&self) -> usize {
        match self {
            JStrRef::Latin1(b) => b.len(),
            JStrRef::Utf16(b) => b.len() / 2,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn units(&self) -> impl Iterator<Item = u16> + '_ {
        let (latin, utf16): (&[u8], &[u8]) = match self {
            JStrRef::Latin1(b) => (b, &[]),
            JStrRef::Utf16(b) => (&[], b),
        };
        latin.iter().map(|&b| u16::from(b)).chain(
            utf16
                .as_chunks::<2>()
                .0
                .iter()
                .map(|c| u16::from_le_bytes(*c)),
        )
    }

    pub fn to_jstr(&self) -> JStr {
        JStr::from_units(self.units().collect())
    }

    pub fn to_string_lossy(&self) -> String {
        match self {
            JStrRef::Latin1(b) => b.iter().map(|&c| char::from(c)).collect(),
            JStrRef::Utf16(_) => String::from_utf16_lossy(&self.units().collect::<Vec<_>>()),
        }
    }

    /// Whether this string equals a Rust string (by UTF-16 code units).
    pub fn eq_str(&self, s: &str) -> bool {
        self.units().eq(s.encode_utf16())
    }
}

/// A string column view.
#[derive(Clone, Copy, Debug)]
pub struct StrCol<'a> {
    s: Section<'a>,
    coders: &'a [u8],
    data: &'a [u8],
}

impl<'a> StrCol<'a> {
    fn new(s: Section<'a>, i: usize) -> Result<Self, WireError> {
        let n = s.count;
        let (head, len) = offsets(s, i, n)?;
        let coders = &s.data[4 * (n + 1)..4 * (n + 1) + n];
        let col = StrCol {
            s,
            coders,
            data: &s.data[head..head + len],
        };
        for (k, &c) in coders.iter().enumerate() {
            let (a, b) = col.bounds(k);
            match c {
                coder::LATIN1 => {}
                coder::UTF16 if (b - a) % 2 == 0 => {}
                coder::NULL if a == b => {}
                c => return err(format!("section {i} cell {k} has coder {c} for {} bytes", b - a)),
            }
        }
        Ok(col)
    }

    fn bounds(&self, i: usize) -> (usize, usize) {
        (
            u32_at(self.s.data, 4 * i) as usize,
            u32_at(self.s.data, 4 * i + 4) as usize,
        )
    }

    pub fn len(&self) -> usize {
        self.s.count
    }

    pub fn is_empty(&self) -> bool {
        self.s.count == 0
    }

    /// Cell `i`, or `None` for a Java null.
    pub fn get(&self, i: usize) -> Option<JStrRef<'a>> {
        assert!(i < self.s.count, "column index {i} out of range");
        let (a, b) = self.bounds(i);
        match self.coders[i] {
            coder::LATIN1 => Some(JStrRef::Latin1(&self.data[a..b])),
            coder::UTF16 => Some(JStrRef::Utf16(&self.data[a..b])),
            _ => None,
        }
    }

    pub fn jstr(&self, i: usize) -> Option<JStr> {
        self.get(i).map(|s| s.to_jstr())
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = Option<JStrRef<'a>>> + '_ {
        (0..self.len()).map(move |i| self.get(i))
    }

    pub fn to_vec(&self) -> Vec<Option<JStr>> {
        self.iter().map(|c| c.map(|s| s.to_jstr())).collect()
    }
}
