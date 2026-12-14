//! `String.format(Locale.US, ...)` / `java.util.Formatter` for the
//! conversions `%b %B %h %H %s %S %c %C %d %o %x %X %n %%` with argument
//! indexes (`n$`, `<`), flags `-#+ 0,(`, width and precision.
//!
//! Floating-point and date/time conversions (`%e %f %g %a %t`) are JVM calls:
//! [`format`] returns [`FormatError::NeedsJvm`] for any format string that
//! contains one, as it does for upper-case conversions of non-ASCII text.
//! `%n` is `"\n"` (the `line.separator` of the Linux JVM).
//!
//! As in Java, the whole format string is parsed first, left to right (so a
//! malformed specifier anywhere is reported before any argument is looked
//! at), then the specifiers are applied in order. Which exception wins when a
//! specifier breaks several rules was settled by black-box comparison.

use super::JStr::JStr;
use super::Throwable::{JavaException, NeedsJvm};
use super::{Character, Long};

/// A `String.format` argument.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FmtArg {
    Null,
    Int(i32),
    Long(i64),
    Short(i16),
    Byte(i8),
    Char(u16),
    Bool(bool),
    Str(JStr),
    /// Any other object that is not `java.util.Formattable`, described by its
    /// runtime class name, `toString()` and `hashCode()` as the JVM gives
    /// them (for example a `java.lang.Double` with the JVM's `Double.toString`
    /// text). A `java.math.BigInteger` used with %d %o %x is a JVM call.
    Object { class: String, to_string: JStr, hash_code: i32 },
}

impl FmtArg {
    fn class_name(&self) -> &str {
        match self {
            FmtArg::Null => "null",
            FmtArg::Int(_) => "java.lang.Integer",
            FmtArg::Long(_) => "java.lang.Long",
            FmtArg::Short(_) => "java.lang.Short",
            FmtArg::Byte(_) => "java.lang.Byte",
            FmtArg::Char(_) => "java.lang.Character",
            FmtArg::Bool(_) => "java.lang.Boolean",
            FmtArg::Str(_) => "java.lang.String",
            FmtArg::Object { class, .. } => class,
        }
    }

    fn java_to_string(&self) -> JStr {
        match self {
            FmtArg::Null => JStr::from("null"),
            FmtArg::Int(v) => JStr::valueOf(v),
            FmtArg::Long(v) => JStr::valueOf(v),
            FmtArg::Short(v) => JStr::valueOf(v),
            FmtArg::Byte(v) => JStr::valueOf(v),
            FmtArg::Char(c) => JStr::valueOf(c),
            FmtArg::Bool(b) => JStr::valueOf(b),
            FmtArg::Str(s) => s.clone(),
            FmtArg::Object { to_string, .. } => to_string.clone(),
        }
    }

    fn java_hash_code(&self) -> i32 {
        match self {
            FmtArg::Null => 0,
            FmtArg::Int(v) => *v,
            FmtArg::Long(v) => Long::hashCode(*v),
            FmtArg::Short(v) => *v as i32,
            FmtArg::Byte(v) => *v as i32,
            FmtArg::Char(c) => *c as i32,
            FmtArg::Bool(b) => {
                if *b {
                    1231
                } else {
                    1237
                }
            }
            FmtArg::Str(s) => s.hashCode(),
            FmtArg::Object { hash_code, .. } => *hash_code,
        }
    }
}

impl From<i32> for FmtArg {
    fn from(v: i32) -> Self {
        FmtArg::Int(v)
    }
}
impl From<i64> for FmtArg {
    fn from(v: i64) -> Self {
        FmtArg::Long(v)
    }
}
impl From<i16> for FmtArg {
    fn from(v: i16) -> Self {
        FmtArg::Short(v)
    }
}
impl From<i8> for FmtArg {
    fn from(v: i8) -> Self {
        FmtArg::Byte(v)
    }
}
impl From<u16> for FmtArg {
    fn from(v: u16) -> Self {
        FmtArg::Char(v)
    }
}
impl From<bool> for FmtArg {
    fn from(v: bool) -> Self {
        FmtArg::Bool(v)
    }
}
impl From<JStr> for FmtArg {
    fn from(v: JStr) -> Self {
        FmtArg::Str(v)
    }
}
impl From<&str> for FmtArg {
    fn from(v: &str) -> Self {
        FmtArg::Str(JStr::from(v))
    }
}

/// Failure of [`format`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FormatError {
    /// The exception `String.format` throws.
    Exception(JavaException),
    /// Outside the clean-room subset; call the JVM.
    NeedsJvm(NeedsJvm),
}

impl From<JavaException> for FormatError {
    fn from(e: JavaException) -> Self {
        FormatError::Exception(e)
    }
}

const F_MINUS: u8 = 1;
const F_SHARP: u8 = 2;
const F_PLUS: u8 = 4;
const F_SPACE: u8 = 8;
const F_ZERO: u8 = 16;
const F_GROUP: u8 = 32;
const F_PAREN: u8 = 64;
const F_PREVIOUS: u8 = 128;
/// Flag characters in the order Java lists them in messages.
const FLAG_ORDER: [(u8, u8); 8] = [
    (F_MINUS, b'-'),
    (F_SHARP, b'#'),
    (F_PLUS, b'+'),
    (F_SPACE, b' '),
    (F_ZERO, b'0'),
    (F_GROUP, b','),
    (F_PAREN, b'('),
    (F_PREVIOUS, b'<'),
];

fn flag_bit(c: u16) -> u8 {
    match c {
        0x2D => F_MINUS,
        0x23 => F_SHARP,
        0x2B => F_PLUS,
        0x20 => F_SPACE,
        0x30 => F_ZERO,
        0x2C => F_GROUP,
        0x28 => F_PAREN,
        0x3C => F_PREVIOUS,
        _ => 0,
    }
}

fn flags_string(f: u8) -> String {
    flags_string_upper(f, false)
}

/// Java's flag list including its upper-case pseudo-flag `^`, which it
/// prints right after `-`.
fn flags_string_upper(f: u8, upper: bool) -> String {
    let mut s = String::new();
    for &(b, c) in FLAG_ORDER.iter() {
        if f & b != 0 {
            s.push(c as char);
        }
        if b == F_MINUS && upper {
            s.push('^');
        }
    }
    s
}

#[derive(Clone, Debug)]
struct Spec {
    /// Explicit argument index (1-based), if given.
    index: Option<i32>,
    flags: u8,
    width: i32,
    precision: i32,
    upper: bool,
    /// Lower-case conversion: b h s c d o x n %
    conv: u8,
}

impl Spec {
    /// The specifier as Java prints it in exception messages.
    fn to_java_string(&self) -> String {
        // Observed form: '%', flags, then the explicit index (dropped for
        // '<' and for %% / %n), width, precision, conversion.
        let mut s = String::from("%");
        s.push_str(&flags_string(self.flags));
        if let Some(i) = self.index {
            if self.flags & F_PREVIOUS == 0 && self.conv != b'%' && self.conv != b'n' {
                s.push_str(&format!("{}$", i));
            }
        }
        if self.width != -1 {
            s.push_str(&self.width.to_string());
        }
        if self.precision != -1 {
            s.push('.');
            s.push_str(&self.precision.to_string());
        }
        let c = if self.upper { self.conv.to_ascii_uppercase() } else { self.conv };
        s.push(c as char);
        s
    }
}

enum Seg {
    Lit(Vec<u16>),
    Spec(Spec),
}

fn exc(class: &'static str, msg: impl Into<JStr>) -> FormatError {
    FormatError::Exception(JavaException::new(class, msg))
}

const UNKNOWN_CONVERSION: &str = "java.util.UnknownFormatConversionException";
const MISMATCH: &str = "java.util.FormatFlagsConversionMismatchException";
const ILLEGAL_FLAGS: &str = "java.util.IllegalFormatFlagsException";
const DUPLICATE_FLAGS: &str = "java.util.DuplicateFormatFlagsException";
const MISSING_WIDTH: &str = "java.util.MissingFormatWidthException";
const ILLEGAL_PRECISION: &str = "java.util.IllegalFormatPrecisionException";
const ILLEGAL_WIDTH: &str = "java.util.IllegalFormatWidthException";
const ILLEGAL_INDEX: &str = "java.util.IllegalFormatArgumentIndexException";
const MISSING_ARGUMENT: &str = "java.util.MissingFormatArgumentException";
const ILLEGAL_CONVERSION: &str = "java.util.IllegalFormatConversionException";
const ILLEGAL_CODE_POINT: &str = "java.util.IllegalFormatCodePointException";

fn unknown_conversion(c: u16) -> FormatError {
    let mut m = JStr::from("Conversion = '");
    m.push_unit(c);
    m.push_str("'");
    exc(UNKNOWN_CONVERSION, m)
}

fn mismatch(conv: u8, flag: u8) -> FormatError {
    exc(MISMATCH, format!("Conversion = {}, Flags = {}", conv as char, flag as char))
}

#[inline]
fn is_digit(c: u16) -> bool {
    (0x30..=0x39).contains(&c)
}

/// Parses a run of decimal digits as a Java int; `None` on overflow.
fn parse_int(d: &[u16]) -> Option<i32> {
    let mut v: i64 = 0;
    for &c in d {
        v = v * 10 + (c - 0x30) as i64;
        if v > i32::MAX as i64 {
            return None;
        }
    }
    Some(v as i32)
}

/// Parses one specifier starting at `fmt[start] == '%'`. Returns the spec and
/// the index just past it.
fn parse_spec(fmt: &[u16], start: usize) -> Result<(Spec, usize), FormatError> {
    let n = fmt.len();
    let fail = || unknown_conversion(if start + 1 < n { fmt[start + 1] } else { b'%' as u16 });
    let mut j = start + 1;
    // (\d+\$)?
    let mut index_digits: Option<(usize, usize)> = None;
    {
        let mut k = j;
        while k < n && is_digit(fmt[k]) {
            k += 1;
        }
        if k > j && k < n && fmt[k] == b'$' as u16 {
            index_digits = Some((j, k));
            j = k + 1;
        }
    }
    // ([-#+ 0,(\<]*)
    let flags_start = j;
    while j < n && flag_bit(fmt[j]) != 0 {
        j += 1;
    }
    let flags_end = j;
    // (\d+)?
    let w_start = j;
    while j < n && is_digit(fmt[j]) {
        j += 1;
    }
    let w_end = j;
    // (\.\d+)?
    let mut p_range: Option<(usize, usize)> = None;
    if j + 1 < n && fmt[j] == b'.' as u16 && is_digit(fmt[j + 1]) {
        let ps = j + 1;
        j += 1;
        while j < n && is_digit(fmt[j]) {
            j += 1;
        }
        p_range = Some((ps, j));
    }
    // ([tT])?([a-zA-Z%])
    if j >= n {
        return Err(fail());
    }
    let c = fmt[j];
    if c == b't' as u16 || c == b'T' as u16 {
        return Err(FormatError::NeedsJvm(NeedsJvm("date/time conversion")));
    }
    if !(c < 0x80 && ((c as u8).is_ascii_alphabetic() || c == b'%' as u16)) {
        return Err(fail());
    }
    j += 1;

    // The specifier matched; now its parts are interpreted in order.
    let index = match index_digits {
        None => None,
        Some((a, b)) => match parse_int(&fmt[a..b]) {
            None => return Err(exc(ILLEGAL_INDEX, "Format argument index: (not representable as int)")),
            Some(0) => return Err(exc(ILLEGAL_INDEX, "Illegal format argument index = 0")),
            Some(i) => Some(i),
        },
    };
    let mut flags = 0u8;
    for &fc in &fmt[flags_start..flags_end] {
        let b = flag_bit(fc);
        if flags & b != 0 {
            return Err(exc(DUPLICATE_FLAGS, format!("Flags = '{}'", fc as u8 as char)));
        }
        flags |= b;
    }
    let width = if w_end > w_start {
        match parse_int(&fmt[w_start..w_end]) {
            Some(w) => w,
            None => return Err(exc(ILLEGAL_WIDTH, i32::MIN.to_string())),
        }
    } else {
        -1
    };
    let precision = match p_range {
        None => -1,
        Some((a, b)) => match parse_int(&fmt[a..b]) {
            Some(p) => p,
            None => return Err(exc(ILLEGAL_PRECISION, i32::MIN.to_string())),
        },
    };
    let c8 = c as u8;
    let (conv, upper) = match c8 {
        b'b' | b'h' | b's' | b'c' | b'd' | b'o' | b'x' | b'n' | b'%' => (c8, false),
        b'B' | b'H' | b'S' | b'C' | b'X' => (c8.to_ascii_lowercase(), true),
        b'e' | b'E' | b'f' | b'g' | b'G' | b'a' | b'A' => {
            return Err(FormatError::NeedsJvm(NeedsJvm("floating-point conversion")))
        }
        _ => return Err(unknown_conversion(c)),
    };
    let spec = Spec { index, flags, width, precision, upper, conv };
    check_spec(&spec)?;
    Ok((spec, j))
}

/// The argument-independent checks Java makes while parsing.
fn check_spec(s: &Spec) -> Result<(), FormatError> {
    let f = s.flags;
    let missing_width = || exc(MISSING_WIDTH, s.to_java_string());
    let bad_flags = |list: &[u8]| -> Result<(), FormatError> {
        for &(b, ch) in FLAG_ORDER.iter() {
            if list.contains(&ch) && f & b != 0 {
                return Err(mismatch(s.conv, ch));
            }
        }
        Ok(())
    };
    match s.conv {
        b'b' | b'h' | b's' => {
            if s.conv != b's' && f & F_SHARP != 0 {
                return Err(mismatch(s.conv, b'#'));
            }
            if s.width == -1 && f & F_MINUS != 0 {
                return Err(missing_width());
            }
            bad_flags(&[b'+', b' ', b'0', b',', b'('])?;
        }
        b'c' => {
            if s.precision != -1 {
                return Err(exc(ILLEGAL_PRECISION, s.precision.to_string()));
            }
            bad_flags(&[b'#', b'+', b' ', b'0', b',', b'('])?;
            if s.width == -1 && f & F_MINUS != 0 {
                return Err(missing_width());
            }
        }
        b'd' | b'o' | b'x' => {
            if s.width == -1 && f & (F_MINUS | F_ZERO) != 0 {
                return Err(missing_width());
            }
            if (f & F_PLUS != 0 && f & F_SPACE != 0) || (f & F_MINUS != 0 && f & F_ZERO != 0) {
                return Err(exc(ILLEGAL_FLAGS, format!("Flags = '{}'", flags_string_upper(f, s.upper))));
            }
            if s.precision != -1 {
                return Err(exc(ILLEGAL_PRECISION, s.precision.to_string()));
            }
            if s.conv == b'd' {
                bad_flags(&[b'#'])?;
            } else {
                bad_flags(&[b','])?;
            }
        }
        b'n' => {
            if s.precision != -1 {
                return Err(exc(ILLEGAL_PRECISION, s.precision.to_string()));
            }
            if s.width != -1 {
                return Err(exc(ILLEGAL_WIDTH, s.width.to_string()));
            }
            if f != 0 {
                return Err(exc(ILLEGAL_FLAGS, format!("Flags = '{}'", flags_string(f))));
            }
        }
        b'%' => {
            if s.precision != -1 {
                return Err(exc(ILLEGAL_PRECISION, s.precision.to_string()));
            }
            if f & !F_MINUS != 0 {
                return Err(exc(ILLEGAL_FLAGS, format!("Flags = '{}'", flags_string(f))));
            }
            if s.width == -1 && f & F_MINUS != 0 {
                return Err(missing_width());
            }
        }
        _ => unreachable!(),
    }
    Ok(())
}

fn parse(fmt: &[u16]) -> Result<Vec<Seg>, FormatError> {
    let mut segs = Vec::new();
    let mut i = 0;
    let mut lit = Vec::new();
    while i < fmt.len() {
        if fmt[i] == b'%' as u16 {
            if !lit.is_empty() {
                segs.push(Seg::Lit(std::mem::take(&mut lit)));
            }
            let (spec, next) = parse_spec(fmt, i)?;
            segs.push(Seg::Spec(spec));
            i = next;
        } else {
            lit.push(fmt[i]);
            i += 1;
        }
    }
    if !lit.is_empty() {
        segs.push(Seg::Lit(lit));
    }
    Ok(segs)
}

fn to_upper(s: Vec<u16>) -> Result<Vec<u16>, FormatError> {
    s.into_iter()
        .map(|c| Character::toUpperCase(c).ok_or(FormatError::NeedsJvm(NeedsJvm("non-ASCII upper-case conversion"))))
        .collect()
}

fn ascii(s: &str) -> Vec<u16> {
    s.bytes().map(|b| b as u16).collect()
}

/// Applies precision (general conversions), upper case and width.
fn finish(spec: &Spec, mut s: Vec<u16>, out: &mut Vec<u16>) -> Result<(), FormatError> {
    if spec.precision != -1 && (spec.precision as usize) < s.len() {
        s.truncate(spec.precision as usize);
    }
    if spec.upper {
        s = to_upper(s)?;
    }
    justify(spec, &s, out);
    Ok(())
}

fn justify(spec: &Spec, s: &[u16], out: &mut Vec<u16>) {
    let pad = if spec.width > s.len() as i32 { spec.width as usize - s.len() } else { 0 };
    if spec.flags & F_MINUS != 0 {
        out.extend_from_slice(s);
        out.extend(std::iter::repeat(b' ' as u16).take(pad));
    } else {
        out.extend(std::iter::repeat(b' ' as u16).take(pad));
        out.extend_from_slice(s);
    }
}

fn illegal_conversion(spec: &Spec, arg: &FmtArg) -> FormatError {
    exc(ILLEGAL_CONVERSION, format!("{} != {}", spec.conv as char, arg.class_name()))
}

/// Integer text for %d (Locale.US): sign handling, grouping, zero padding.
fn format_decimal(spec: &Spec, v: i64) -> Vec<u16> {
    let f = spec.flags;
    let neg = v < 0;
    let mut digits = Vec::with_capacity(24);
    Long::unsigned_digits(v.unsigned_abs(), 10, &mut digits);
    if f & F_GROUP != 0 {
        let mut g = Vec::with_capacity(digits.len() + digits.len() / 3);
        for (i, &d) in digits.iter().enumerate() {
            if i > 0 && (digits.len() - i) % 3 == 0 {
                g.push(b',');
            }
            g.push(d);
        }
        digits = g;
    }
    let (prefix, suffix): (&[u8], &[u8]) = if neg {
        if f & F_PAREN != 0 {
            (b"(", b")")
        } else {
            (b"-", b"")
        }
    } else if f & F_PLUS != 0 {
        (b"+", b"")
    } else if f & F_SPACE != 0 {
        (b" ", b"")
    } else {
        (b"", b"")
    };
    let mut s = Vec::with_capacity(spec.width.max(0) as usize + 26);
    s.extend(prefix.iter().map(|&b| b as u16));
    if f & F_ZERO != 0 {
        let used = prefix.len() + digits.len() + suffix.len();
        if (spec.width as usize) > used {
            s.extend(std::iter::repeat(b'0' as u16).take(spec.width as usize - used));
        }
    }
    s.extend(digits.iter().map(|&b| b as u16));
    s.extend(suffix.iter().map(|&b| b as u16));
    s
}

/// Integer text for %o / %x: two's complement of the argument's type.
fn format_radix(spec: &Spec, unsigned: u64, radix: u32) -> Vec<u16> {
    let mut digits = Vec::with_capacity(24);
    Long::unsigned_digits(unsigned, radix, &mut digits);
    let prefix: &[u8] = if spec.flags & F_SHARP != 0 {
        if radix == 16 {
            b"0x"
        } else {
            b"0"
        }
    } else {
        b""
    };
    let mut s: Vec<u16> = prefix.iter().map(|&b| b as u16).collect();
    if spec.flags & F_ZERO != 0 {
        let used = prefix.len() + digits.len();
        if (spec.width as usize) > used {
            s.extend(std::iter::repeat(b'0' as u16).take(spec.width as usize - used));
        }
    }
    s.extend(digits.iter().map(|&b| b as u16));
    s
}

fn print_spec(spec: &Spec, arg: &FmtArg, out: &mut Vec<u16>) -> Result<(), FormatError> {
    match spec.conv {
        b'b' => {
            let s = match arg {
                FmtArg::Null => "false",
                FmtArg::Bool(false) => "false",
                _ => "true",
            };
            finish(spec, ascii(s), out)
        }
        b'h' => {
            let s = match arg {
                FmtArg::Null => ascii("null"),
                a => ascii(&format!("{:x}", a.java_hash_code() as u32)),
            };
            finish(spec, s, out)
        }
        b's' => {
            if spec.flags & F_SHARP != 0 {
                return Err(mismatch(b's', b'#'));
            }
            finish(spec, arg.java_to_string().into_units(), out)
        }
        b'c' => {
            let cp: i32 = match arg {
                FmtArg::Null => return finish(spec, ascii("null"), out),
                FmtArg::Char(c) => *c as i32,
                FmtArg::Byte(b) => *b as i32,
                FmtArg::Short(v) => *v as i32,
                FmtArg::Int(v) => *v,
                a => return Err(illegal_conversion(spec, a)),
            };
            if let FmtArg::Char(c) = arg {
                return finish(spec, vec![*c], out);
            }
            if !Character::isValidCodePoint(cp) {
                return Err(exc(ILLEGAL_CODE_POINT, format!("Code point = 0x{:x}", cp as u32)));
            }
            let units = Character::toChars(cp).expect("valid code point");
            finish(spec, units, out)
        }
        b'd' | b'o' | b'x' => {
            let (v, unsigned): (i64, u64) = match arg {
                FmtArg::Null => return finish(spec, ascii("null"), out),
                FmtArg::Int(v) => (*v as i64, *v as u32 as u64),
                FmtArg::Long(v) => (*v, *v as u64),
                FmtArg::Short(v) => (*v as i64, *v as u16 as u64),
                FmtArg::Byte(v) => (*v as i64, *v as u8 as u64),
                FmtArg::Object { class, .. } if class == "java.math.BigInteger" => {
                    return Err(FormatError::NeedsJvm(NeedsJvm("BigInteger integral conversion")))
                }
                a => return Err(illegal_conversion(spec, a)),
            };
            let s = if spec.conv == b'd' {
                format_decimal(spec, v)
            } else {
                for &(b, ch) in &[(F_PAREN, b'('), (F_PLUS, b'+'), (F_SPACE, b' ')] {
                    if spec.flags & b != 0 {
                        return Err(mismatch(spec.conv, ch));
                    }
                }
                format_radix(spec, unsigned, if spec.conv == b'x' { 16 } else { 8 })
            };
            finish(spec, s, out)
        }
        _ => unreachable!(),
    }
}

/// `String.format(Locale.US, fmt, args)`.
pub fn format(fmt: &JStr, args: &[FmtArg]) -> Result<JStr, FormatError> {
    let segs = parse(fmt.as_units())?;
    let mut out: Vec<u16> = Vec::with_capacity(fmt.as_units().len() + 16);
    let mut ordinary = 0usize;
    let mut last: Option<usize> = None;
    for seg in &segs {
        let spec = match seg {
            Seg::Lit(l) => {
                out.extend_from_slice(l);
                continue;
            }
            Seg::Spec(s) => s,
        };
        match spec.conv {
            b'n' => {
                out.push(b'\n' as u16);
                continue;
            }
            b'%' => {
                justify(spec, &[b'%' as u16], &mut out);
                continue;
            }
            _ => {}
        }
        let missing = || exc(MISSING_ARGUMENT, format!("Format specifier '{}'", spec.to_java_string()));
        let idx = if spec.flags & F_PREVIOUS != 0 {
            last.ok_or_else(missing)?
        } else if let Some(i) = spec.index {
            let i = i as usize - 1;
            if i >= args.len() {
                return Err(missing());
            }
            i
        } else {
            if ordinary >= args.len() {
                return Err(missing());
            }
            ordinary += 1;
            ordinary - 1
        };
        last = Some(idx);
        print_spec(spec, &args[idx], &mut out)?;
    }
    Ok(JStr::from_units(out))
}

/// `String.format(Locale.US, fmt, args)` with a Rust format string.
pub fn format_str(fmt: &str, args: &[FmtArg]) -> Result<JStr, FormatError> {
    format(&JStr::from(fmt), args)
}
