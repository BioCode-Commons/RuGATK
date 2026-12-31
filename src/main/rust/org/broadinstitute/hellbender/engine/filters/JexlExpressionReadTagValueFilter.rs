//! Lazy, ordered JEXL predicates over GATKRead.getAttributeAsString.
//! Only the read-only scalar expression language is evaluated. This adapter
//! does not resolve arbitrary classes, constructors or reflective calls.
#![allow(non_snake_case)]
use super::{unsupported, Failure, HtsResult, SAMRecord};
use num_bigint::{BigInt, Sign};
use ruhtsjdk::htsjdk::samtools::{SAMTag, SAMTagValue};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Genotype, GenotypeJEXLContext, JexlRecordContext, JexlRecordValue, VariantAttribute,
    VariantContext, VariantJEXLContext,
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr, jls, throwable::JResult},
    util::regex::pattern::Pattern,
};
use std::{borrow::Cow, cell::Cell, cmp::Ordering, sync::OnceLock};

pub(crate) struct JexlExpressionReadTagValueFilter<'a> {
    filterExpressions: &'a [String],
    jexlExprs: OnceLock<HtsResult<Vec<Expression<'a>>>>,
}

impl<'a> JexlExpressionReadTagValueFilter<'a> {
    pub(crate) fn new(filterExpressions: &'a [String]) -> Self {
        Self {
            filterExpressions,
            jexlExprs: OnceLock::new(),
        }
    }

    pub(crate) fn test(&self, read: &SAMRecord) -> HtsResult<bool> {
        // Construct the whole list on reaching the first read, even if the
        // first predicate will reject it. Only evaluation short-circuits.
        let list = self
            .jexlExprs
            .get_or_init(|| {
                self.filterExpressions
                    .iter()
                    .map(|s| Expression::compile(s))
                    .collect()
            })
            .as_ref()
            .map_err(|e| Failure(e.0, e.1.clone()))?;
        for expr in list {
            let context = GATKReadJexlContext {
                input: Input::Read(read),
                missing: Cell::new(false),
                source: expr.source,
                last: Cell::new(None),
            };
            match expr.root.evaluate(&context)? {
                Value::Bool(true) => (),
                Value::Null => return Err(Failure(3, r#"java.lang.NullPointerException: Cannot invoke "Object.equals(Object)" because "v" is null"#.into())),
                _ => return Ok(false),
            }
        }
        Ok(true)
    }
}

#[derive(Clone, Copy)]
struct TagRef<'a> {
    name: &'a str,
    pos: usize,
    key: Option<i16>,
    integer_operand: bool,
}
impl<'a> TagRef<'a> {
    fn new(name: &'a str, pos: usize) -> Self {
        // Compile the immutable key once. Defer errors until a lookup
        // actually happens, so an invalid name can still short-circuit.
        let key = match name.as_bytes() {
            [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric() => {
                SAMTag::makeBinaryTag(name).ok()
            }
            _ => None,
        };
        Self { name, pos, key, integer_operand: false }
    }
}

#[derive(Clone, Copy)]
enum Input<'a> {
    Read(&'a SAMRecord),
    Record(JexlRecordContext<'a>),
}

/// A read-only JEXL predicate over the same typed records as HTSJDK.
/// The source and literal nodes borrow the argument for the whole traversal.
pub(crate) struct RecordExpression<'a>(Expression<'a>);

impl<'a> RecordExpression<'a> {
    pub(crate) fn compile(raw: &'a str) -> HtsResult<Self> {
        Expression::parse_source(raw, true).map(Self)
    }

    pub(crate) fn evaluate(
        &self,
        site: &VariantContext,
        sample: Option<&Genotype>,
    ) -> HtsResult<Option<bool>> {
        let record = match sample {
            Some(g) => GenotypeJEXLContext::forRecord(site, g),
            None => VariantJEXLContext::forRecord(site),
        };
        let context = GATKReadJexlContext {
            input: Input::Record(record),
            source: self.0.source,
            last: Cell::new(None),
            missing: Cell::new(false),
        };
        let result = self.0.root.evaluate(&context);
        // A missing lookup aborts the current expression. The caller chooses
        // the policy once, after evaluation of any short-circuiting branches.
        if context.missing.get() {
            return Ok(None);
        }
        match result? {
            Value::Bool(value) => Ok(Some(value)),
            Value::Null => Ok(None),
            _ => Err(Failure(3, "JEXL predicate must evaluate to a Boolean".into())),
        }
    }
}

fn attribute(value: VariantAttribute) -> HtsResult<Value<'static>> {
    use VariantAttribute as A;
    Ok(match value {
        A::Null => Value::Null,
        A::Missing => Value::Text(Cow::Borrowed(".")),
        A::Integer(i) => Value::Integer(i64::from(i)),
        A::Long(i) => Value::Long(i),
        A::Float(n) => Value::Single(FloatLiteral::new(n)?),
        A::Double(n) => Value::Real(n),
        A::String(text) => Value::Text(Cow::Owned(text)),
        A::Character(c) => Value::Text(Cow::Owned(c.to_string())),
        A::Boolean(b) => Value::Bool(b),
        A::List(items) => Value::Array(items.into_iter().map(attribute).collect::<HtsResult<_>>()?),
        A::Integers(items) => Value::Array(
            items.into_iter().map(|i| Value::Integer(i64::from(i))).collect(),
        ),
        A::Doubles(items) => Value::Array(items.into_iter().map(Value::Real).collect()),
        _ => return Err(Failure(69, "Unsupported JEXL attribute type".into())),
    })
}

fn record_lookup<'a>(
    record: JexlRecordContext<'a>,
    name: &str,
) -> HtsResult<Option<JexlRecordValue<'a>>> {
    record.get(name).map_err(|e| crate::queryname_sam::exception(e.className(), &e))
}

// Resolve untrusted method names at compile time, before opening the VCF.
// Only an explicit, read-only accessor can become an executable node.
enum RecordAccessor {
    Sample(fn(&Genotype) -> bool),
    Quality,
    Filtered,
}

impl RecordAccessor {
    fn resolve(key: &str, name: &str) -> HtsResult<Self> {
        Ok(match (key, name) {
            ("g", "isHet") => Self::Sample(Genotype::isHet),
            ("g", "isHom") => Self::Sample(Genotype::isHom),
            ("g", "isHomRef") => Self::Sample(Genotype::isHomRef),
            ("g", "isHomVar") => Self::Sample(Genotype::isHomVar),
            ("g", "isNoCall") => Self::Sample(Genotype::isNoCall),
            ("g", "isCalled") => Self::Sample(Genotype::isCalled),
            ("g", "isMixed") => Self::Sample(Genotype::isMixed),
            ("g", "isAvailable") => Self::Sample(Genotype::isAvailable),
            ("g", "isFiltered") => Self::Sample(Genotype::isFiltered),
            ("vc", "getPhredScaledQual") => Self::Quality,
            ("vc", "isFiltered") => Self::Filtered,
            _ => return Err(Failure(69, format!("Unsupported JEXL accessor {key}.{name}"))),
        })
    }

    fn read(&self, ctx: &GATKReadJexlContext<'_>) -> HtsResult<Value<'static>> {
        let Input::Record(record) = ctx.input else {
            return Err(unsupported("JEXL record accessor"));
        };
        let key = if matches!(self, Self::Sample(_)) { "g" } else { "vc" };
        Ok(match (self, record_lookup(record, key)?) {
            (Self::Sample(read), Some(JexlRecordValue::Sample(g))) => Value::Bool(read(g)),
            (Self::Quality, Some(JexlRecordValue::Site(vc))) => Value::Real(vc.getPhredScaledQual()),
            (Self::Filtered, Some(JexlRecordValue::Site(vc))) => Value::Bool(vc.isFiltered()),
            _ => {
                ctx.missing.set(true);
                return Err(Failure(3, "Missing JEXL method receiver".into()));
            }
        })
    }
}

struct GATKReadJexlContext<'a> {
    input: Input<'a>,
    missing: Cell<bool>,
    source: &'a str,
    // Tags form a linked list. Reuse only the last raw lookup in this
    // record and expression. Each occurrence still chooses its own view.
    last: Cell<Option<(i16, Option<&'a SAMTagValue>)>>,
}
impl<'a> GATKReadJexlContext<'a> {
    fn lookup(&self, tag: TagRef<'_>) -> HtsResult<Value<'a>> {
        let name = tag.name;
        let read = match self.input {
            Input::Read(read) => read,
            Input::Record(record) => return match record_lookup(record, name)? {
                None => Ok(Value::Null),
                Some(JexlRecordValue::Attribute(v)) => attribute(v),
                _ => Err(Failure(69, "JEXL record requires an explicit accessor".into())),
            },
        };
        let Some(key) = tag.key else {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Read attribute {name} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/")));
        };
        let value = match self.last.get() {
            Some((previous, value)) if previous == key => value,
            _ => {
                let value = read.getAttribute(key)
                    .map_err(|e| crate::queryname_sam::exception(e.className(), e))?;
                self.last.set(Some((key, value)));
                value
            }
        };
        let decimal = |n: i64| {
            // An attribute logically remains a String. Only bypass its
            // decimal spelling when the surrounding operator must parse
            // it as an integer. Do not introduce a Long wrapper here:
            // it would inhibit narrowing after arithmetic cancellation.
            if tag.integer_operand && i32::try_from(n).is_ok() {
                Value::Integer(n)
            } else {
                Value::Text(Cow::Owned(n.to_string()))
            }
        };
        Ok(crate::read_utils_native::mapAttributeAsString(value, name, Value::Text, decimal)?
            .unwrap_or(Value::Null))
    }

    fn get(&self, tag: TagRef<'_>) -> HtsResult<Value<'a>> {
        let value = self.lookup(tag)?;
        if !matches!(value, Value::Null) {
            return Ok(value);
        }
        if let Input::Record(_) = self.input {
            self.missing.set(true);
            return Err(Failure(3, "Missing JEXL variable".into()));
        }
        let TagRef { name, pos, .. } = tag;
        let where_ = self.location(pos, pos + name.len());
        Err(Failure(3, format!("org.apache.commons.jexl2.JexlException$Variable: {where_} undefined variable {name}")))
    }

    #[cold]
    fn location(&self, start: usize, end: usize) -> String {
        // JEXL reports UTF-16 offsets in the Debugger's rendering, not
        // offsets in the user's expression. Render only after a failure.
        let (text, from, to) = Parser::debug(self.source, start, end)
            .unwrap_or_else(|| (self.source.to_owned(), start, end));
        let first = text[..from].encode_utf16().count();
        let last = first + text[from..to].encode_utf16().count();
        format!("![{first},{last}]: '{text};'")
    }

    fn set(&self) -> Failure {
        Failure(
            3,
            "java.lang.IllegalArgumentException: setting attributes is not allowed".into(),
        )
    }
}

#[derive(Clone, Copy)]
struct FloatLiteral {
    raw: f32,
    as_double: f64,
}
impl FloatLiteral {
    fn new(raw: f32) -> HtsResult<Self> {
        // JEXL2 converts Float with Double.parseDouble(String.valueOf(f)).
        // Widening the binary f32 directly changes comparisons such as
        // 0.1F == 0.1D. Compute the decimal promotion once per literal.
        let rendered = JStr::from(double::floatToString(raw));
        let as_double = double::parseDouble(&rendered).map_err(|e| Failure(3, e.to_string()))?;
        Ok(Self { raw, as_double })
    }
}

#[derive(Clone)]
enum Value<'a> {
    Text(Cow<'a, str>),
    // Escaped strings containing at least one unpaired UTF-16 surrogate.
    // Keep those exact units for comparisons, even when diagnostics later
    // encode the unpaired units as question marks.
    Units(Cow<'a, JStr>),
    Byte(i8),
    Short(i16),
    Integer(i64),
    Long(i64),
    // Literal BigIntegers live in the parsed expression. Evaluating a
    // reference to one does not allocate another copy for every record.
    Big(Cow<'a, BigInt>),
    Single(FloatLiteral),
    Real(f64),
    Bool(bool),
    Array(Vec<Value<'a>>),
    Null,
}
impl Value<'_> {
    fn from_utf16(units: JStr) -> Self {
        match units.to_rust_string() {
            Ok(s) => Self::Text(Cow::Owned(s)),
            Err(_) => Self::Units(Cow::Owned(units)),
        }
    }
    fn truth(&self) -> bool {
        match self {
            Self::Text(s) => !s.is_empty() && s != "false",
            Self::Units(_) => true,
            Self::Bool(b) => *b,
            Self::Byte(n) => *n != 0,
            Self::Short(n) => *n != 0,
            Self::Integer(n) | Self::Long(n) => *n != 0,
            Self::Big(n) => n.sign() != Sign::NoSign,
            Self::Single(x) => x.raw != 0.0 && !x.raw.is_nan(),
            Self::Real(x) => *x != 0.0 && !x.is_nan(),
            Self::Null | Self::Array(_) => false,
        }
    }
    fn long(&self) -> HtsResult<i64> {
        match self {
            Self::Byte(n) => Ok(i64::from(*n)),
            Self::Short(n) => Ok(i64::from(*n)),
            Self::Integer(i) | Self::Long(i) => Ok(*i),
            Self::Text(s) if s.is_empty() => Ok(0),
            // parseLong accepts decimal digits from the Unicode BMP via
            // Character.digit(char, 10), not just ASCII digits.
            Self::Text(s) => ruhtsjdk::htsjdk::samtools::util::FormatUtil::new()
                .parseLong(s.as_ref())
                .map_err(|m| Failure(3, format!("java.lang.NumberFormatException: {m}"))),
            Self::Units(s) => Err(Failure(3, format!(
                "java.lang.NumberFormatException: For input string: \"{}\"", diagnostic_text(s)
            ))),
            Self::Bool(b) => Ok(i64::from(*b)),
            _ => Err(unsupported("JEXL integer operand")),
        }
    }
    fn bit_operand(&self) -> HtsResult<i64> {
        match self {
            // JEXL2's toLong returns 0 directly for non-NaN Double.
            // Its NaN branch calls Double.longValue(), also returning 0.
            // Float uses Number.longValue() on the original f32 instead.
            Self::Real(_) => Ok(0),
            Self::Single(n) => Ok(jls::f2l(n.raw)),
            Self::Big(n) => {
                // BigInteger.longValue() takes the low 64 bits of the
                // signed value. The iterator yields the magnitude first.
                let low = n.iter_u64_digits().next().unwrap_or(0) as i64;
                Ok(if n.sign() == Sign::Minus { low.wrapping_neg() } else { low })
            }
            _ => self.long(),
        }
    }
    fn int_value(&self) -> HtsResult<i32> {
        match self {
            Self::Single(n) => Ok(jls::f2i(n.raw)),
            Self::Real(n) => Ok(jls::d2i(*n)),
            _ => Ok(self.bit_operand()? as i32),
        }
    }
    fn float_value(&self) -> HtsResult<f32> {
        match self {
            Self::Single(n) => Ok(n.raw),
            Self::Real(n) => Ok(jls::d2f(*n)),
            Self::Big(_) => ruhtsjdk::htsjdk::samtools::util::FormatUtil::new()
                .parseFloat(&self.scalar_string()?)
                .map_err(|m| Failure(3, format!("java.lang.NumberFormatException: {m}"))),
            _ => Ok(jls::l2f(self.long()?)),
        }
    }
    // Comparisons use Long.parseLong on the untrimmed input. Integer
    // arithmetic goes through BigInteger, including its blank-string case
    // and the smaller failing digit group reported for invalid input.
    fn small_integer(&self) -> HtsResult<i64> {
        if matches!(self, Self::Text(s) if s.bytes().all(|c| c <= b' ')) {
            return Ok(0);
        }
        self.long()
    }
    fn real(&self) -> HtsResult<f64> {
        match self {
            Self::Single(n) => Ok(n.as_double),
            Self::Real(n) => Ok(*n),
            Self::Text(s) if s.trim_matches(|c: char| c <= ' ').is_empty() => Ok(f64::NAN),
            Self::Big(n) => double::parseDouble(&JStr::from(n.to_string()))
                .map_err(|e| Failure(3, e.to_string())),
            Self::Text(s) => {
                double::parseDouble(&JStr::from(s.as_ref())).map_err(|e| Failure(3, e.to_string()))
            }
            Self::Units(s) => double::parseDouble(s.as_ref()).map_err(|e| {
                let message = match e.message.as_ref() {
                    Some(detail) => format!("{}: {}", e.class, diagnostic_text(detail)),
                    None => e.class.to_owned(),
                };
                Failure(3, message)
            }),
            v => Ok(v.long()? as f64),
        }
    }
    fn text(&self) -> HtsResult<&str> {
        if let Self::Text(s) = self {
            Ok(s)
        } else {
            Err(unsupported("JEXL string operand"))
        }
    }
    // Return the exact literal matched by an unflagged whole-string pattern,
    // or preserve the original expression for Pattern.compile. Only a
    // backslash directly quoting punctuation may be removed here.
    fn into_plain_pattern(self) -> Result<Self, Self> {
        let special = |c: u8| b"\\.^$|?*+()[]{}".contains(&c);
        match &self {
            Self::Text(s) => {
                let mut raw = s.bytes().enumerate();
                let mut literal = String::new();
                let mut start = 0;
                while let Some((i, b)) = raw.next() {
                    if b == b'\\' {
                        let Some((_, c)) = raw.next() else { return Err(self) };
                        if !special(c) { return Err(self) }
                        // Both byte offsets are ASCII boundaries.
                        literal.push_str(&s[start..i]);
                        literal.push(char::from(c));
                        start = i + 2;
                    } else if special(b) {
                        return Err(self);
                    }
                }
                if start == 0 {
                    return Ok(self);
                }
                literal.push_str(&s[start..]);
                Ok(Self::Text(Cow::Owned(literal)))
            }
            Self::Units(s) => {
                let units = s.as_units();
                if !units.iter().any(|&u| u < 128 && special(u as u8)) {
                    return Ok(self);
                }
                // A single complete Java literal quote can itself contain
                // unpaired code units, even between punctuation characters.
                if let Some(rest) = units.strip_prefix(&[92, 81]) {
                    if let Some(body) = rest.strip_suffix(&[92, 69]) {
                        if !body.windows(2).any(|pair| pair == [92, 69]) {
                            return Ok(Self::from_utf16(JStr::from_slice(body)));
                        }
                    }
                }
                Err(self)
            }
            _ => Err(self),
        }
    }
    fn compile_pattern(&self) -> HtsResult<JResult<Box<Pattern>>> {
        let Self::Units(units) = self else {
            return Ok(Pattern::compile(self.text()?).map(Box::new));
        };
        // Pattern accepts UTF-8 source but supports all Java code points in
        // hexadecimal escapes. A lone surrogate is one regex atom. Preserve
        // its original position for errors, including errors just after it.
        use std::fmt::Write;
        let mut escaped = String::new();
        let mut position = Vec::new();
        let mut slash = false;
        let mut end = 0;
        for (i, point) in char::decode_utf16(units.as_units().iter().copied()).enumerate() {
            end = i + 1;
            match point {
                Ok(c) => {
                    // Quoted sections and control escapes change how the
                    // next input character is parsed. Do not reinterpret
                    // an isolated unit inside either construct.
                    if slash && matches!(c, 'Q' | 'c') {
                        return Err(unsupported("JEXL string operand"));
                    }
                    slash = !slash && c == '\\';
                    escaped.push(c);
                    position.push(i);
                }
                Err(e) => {
                    if slash {
                        // Java permits a backslash to quote this unit.
                        escaped.pop();
                        position.pop();
                        slash = false;
                    }
                    write!(&mut escaped, r"\x{{{:04x}}}", e.unpaired_surrogate())
                        .expect("writing to a String");
                    position.extend([i; 8]);
                }
            }
        }
        position.push(end);
        let mut compiled = Pattern::compile(&escaped).map(Box::new);
        if let Err(e) = &mut compiled {
            if e.class == "java.util.regex.PatternSyntaxException" {
                let detail = e.message.as_ref().and_then(|m| m.to_rust_string().ok())
                    .ok_or_else(|| unsupported("JEXL pattern diagnostic"))?;
                let headline = detail.split('\n').next().unwrap_or_default();
                let raw = diagnostic_text(units);
                let message = if let Some((reason, index)) = headline.rsplit_once(" near index ") {
                    let p = index.parse::<usize>().ok()
                        .and_then(|n| position.get(n).copied())
                        .ok_or_else(|| unsupported("JEXL pattern position"))?;
                    let mut msg = format!("{reason} near index {p}\n{raw}");
                    if p < units.as_units().len() {
                        write!(msg, "\n{}^", " ".repeat(p)).expect("writing to a String");
                    }
                    msg
                } else {
                    format!("{headline}\n{raw}")
                };
                e.message = Some(JStr::from(message));
            }
        }
        Ok(compiled)
    }
    fn regex_subject(&self) -> HtsResult<Cow<'_, str>> {
        match self {
            // The regex VM accepts a Rust string. Preserve the original
            // failure instead of replacing unpaired code units or inventing
            // the JVM identity string of an array.
            Self::Units(_) | Self::Array(_) => Err(unsupported("JEXL string operand")),
            _ => self.scalar_string(),
        }
    }
    fn matches_plain(&self, pattern: &Self) -> HtsResult<bool> {
        if matches!(self, Self::Text(_) | Self::Units(_)) {
            return Ok(self.boxed_equals(pattern));
        }
        match pattern {
            Self::Text(s) => Ok(self.regex_subject()?.as_ref() == s.as_ref()),
            // A rendered number or Boolean cannot have a lone surrogate.
            _ => Ok(false),
        }
    }
    fn units(&self) -> HtsResult<Cow<'_, JStr>> {
        match self {
            Self::Units(s) => Ok(Cow::Borrowed(s.as_ref())),
            _ => Ok(Cow::Owned(JStr::from(self.text()?))),
        }
    }
    fn length(&self) -> HtsResult<i64> {
        match self {
            Self::Units(s) => Ok(i64::from(s.length())),
            _ => Ok(self.text()?.encode_utf16().count() as i64),
        }
    }
    fn string_blank(&self) -> bool {
        // A string represented by Units contains an unpaired surrogate,
        // which is never Java whitespace.
        matches!(self, Self::Text(s) if s.encode_utf16().all(|c|
            matches!(c, 9..=13 | 28..=32 | 0x1680 | 0x2000..=0x2006 | 0x2008..=0x200a |
                0x2028 | 0x2029 | 0x205f | 0x3000)
        ))
    }
    fn string_trim(self) -> Self {
        // String.trim uses code units at most U+0020, even when isBlank
        // recognizes additional Unicode whitespace. Keep borrowed tags.
        match self {
            Self::Text(Cow::Borrowed(s)) => {
                Self::Text(Cow::Borrowed(s.trim_matches(|c: char| c <= ' ')))
            }
            Self::Text(Cow::Owned(mut s)) => {
                s.truncate(s.trim_end_matches(|c: char| c <= ' ').len());
                let first = s.len() - s.trim_start_matches(|c: char| c <= ' ').len();
                if first != 0 {
                    s.replace_range(..first, "");
                }
                Self::Text(Cow::Owned(s))
            }
            Self::Units(s) => Self::from_utf16(s.trim()),
            other => other,
        }
    }
    fn method_index(&self) -> Option<i32> {
        // For an int parameter JEXL can narrow a representable integral
        // wrapper. This differs from array access, which calls intValue().
        match self {
            Self::Byte(n) => Some(i32::from(*n)),
            Self::Short(n) => Some(i32::from(*n)),
            Self::Integer(n) | Self::Long(n) => i32::try_from(*n).ok(),
            Self::Big(n) => i32::try_from(n.as_ref()).ok(),
            _ => None,
        }
    }
    fn string_range(
        &self,
        name: &str,
        arg: &Self,
        last: Option<&Self>,
        span: SourceSpan,
        ctx: &GATKReadJexlContext<'_>,
    ) -> HtsResult<Self> {
        let missing = || span.missing_method(ctx, name);
        if !matches!(self, Self::Text(_) | Self::Units(_)) {
            return Err(missing());
        }
        let offset = last.map(|n| n.method_index().ok_or_else(missing)).transpose()?;
        let source = self.units()?;
        if name == "substring" {
            let start = arg.method_index().ok_or_else(missing)?;
            return source.substring_range(start, offset.unwrap_or_else(|| source.length()))
                .map(Self::from_utf16)
                .map_err(|_| span.method_error(ctx));
        }
        let reverse = name == "lastIndexOf";
        let term = match arg {
            Self::Null => return Err(span.method_error(ctx)),
            Self::Text(_) | Self::Units(_) => arg.units()?,
            _ if name == "startsWith" => return Err(missing()),
            _ => {
                let code = arg.method_index().ok_or_else(missing)?;
                if offset.is_none() {
                    let at = if reverse { source.lastIndexOf_char(code) } else { source.indexOf_char(code) };
                    return Ok(Self::Integer(i64::from(at)));
                }
                let mut text = JStr::new();
                if let Ok(unit) = u16::try_from(code) {
                    text.push_unit(unit);
                } else if let Some(c) = char::from_u32(code as u32) {
                    let mut pair = [0; 2];
                    for &unit in c.encode_utf16(&mut pair).iter() {
                        text.push_unit(unit);
                    }
                } else {
                    return Ok(Self::Integer(-1));
                }
                Cow::Owned(text)
            }
        };
        let (s, pattern) = (source.as_units(), term.as_units());
        let from = offset.unwrap_or_else(|| if reverse { source.length() } else { 0 });
        if name == "startsWith" {
            return Ok(Self::Bool(from >= 0 && s.get(from as usize..)
                .is_some_and(|suffix| suffix.starts_with(pattern))));
        }
        // Offsets are UTF-16 code units, including positions inside a
        // surrogate pair. Empty needles use Java's clamped starting index.
        let found = if reverse && from < 0 {
            None
        } else if pattern.is_empty() {
            Some((from.max(0) as usize).min(s.len()))
        } else if pattern.len() > s.len() {
            None
        } else if reverse {
            let last = (from as usize).min(s.len() - pattern.len());
            s[..last + pattern.len()].windows(pattern.len()).rposition(|part| part == pattern)
        } else {
            let start = from.max(0) as usize;
            s.get(start..).and_then(|tail| tail.windows(pattern.len()).position(|part| part == pattern))
                .map(|i| start + i)
        };
        Ok(Self::Integer(found.map_or(-1, |i| i as i64)))
    }
    fn boxed_equals(&self, rhs: &Self) -> bool {
        // Wrapper equals is type-sensitive and distinguishes signed zeros.
        // JEXL's == has its own coercion and comparison rules.
        match (self, rhs) {
            (Self::Text(a), Self::Text(b)) => a == b,
            (Self::Big(a), Self::Big(b)) => a == b,
            (Self::Units(a), Self::Units(b)) => a == b,
            (Self::Byte(a), Self::Byte(b)) => a == b,
            (Self::Short(a), Self::Short(b)) => a == b,
            (Self::Integer(a), Self::Integer(b)) | (Self::Long(a), Self::Long(b)) => a == b,
            (Self::Single(a), Self::Single(b)) => {
                a.raw.to_bits() == b.raw.to_bits() || (a.raw.is_nan() && b.raw.is_nan())
            }
            (Self::Real(a), Self::Real(b)) => {
                a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
            }
            (Self::Bool(a), Self::Bool(b)) => a == b,
            (Self::Null, Self::Null) => true,
            _ => false,
        }
    }
    fn scalar_method(self, name: &str, span: SourceSpan, ctx: &GATKReadJexlContext<'_>) -> HtsResult<Self> {
        // Explicit, zero-argument operations only. A SAM tag remains a
        // String even if its contents happen to be numeric.
        let missing = || span.missing_method(ctx, name);
        if matches!(self, Self::Text(_) | Self::Units(_)) {
            return Ok(match name {
                "length" => Self::Integer(self.length()?),
                "isEmpty" => Self::Bool(self.empty()?),
                "isBlank" => Self::Bool(self.string_blank()),
                "trim" => self.string_trim(),
                "toString" => self,
                _ => return Err(missing()),
            });
        }
        if matches!(self, Self::Array(_)) {
            return Err(unsupported("JEXL array method"));
        }
        if name == "toString" {
            return Ok(Self::Text(Cow::Owned(self.scalar_string()?.into_owned())));
        }
        if let Self::Bool(_) = self {
            return if name == "booleanValue" { Ok(self) } else { Err(missing()) };
        }
        Ok(match name {
            "byteValue" => Self::Byte(jls::i2b(self.int_value()?)),
            "shortValue" => Self::Short(jls::i2s(self.int_value()?)),
            "intValue" => Self::Integer(i64::from(self.int_value()?)),
            "longValue" => Self::Long(match self {
                Self::Real(x) => jls::d2l(x),
                _ => self.bit_operand()?,
            }),
            "floatValue" => match self {
                Self::Single(_) => self,
                _ => Self::Single(FloatLiteral::new(self.float_value()?)?),
            },
            // Float.doubleValue() widens directly. JEXL's implicit
            // promotion instead parses Float.toString().
            "doubleValue" => Self::Real(match self {
                Self::Single(x) => f64::from(x.raw),
                _ => self.real()?,
            }),
            "isInfinite" => Self::Bool(match self {
                Self::Single(x) => x.raw.is_infinite(),
                Self::Real(x) => x.is_infinite(),
                _ => return Err(missing()),
            }),
            "isNaN" => Self::Bool(match self {
                Self::Single(x) => x.raw.is_nan(),
                Self::Real(x) => x.is_nan(),
                _ => return Err(missing()),
            }),
            _ => return Err(missing()),
        })
    }
    fn size(self, span: SourceSpan, ctx: &GATKReadJexlContext<'_>, method: bool) -> HtsResult<Self> {
        let class = match self {
            Self::Text(_) | Self::Units(_) => return Ok(Self::Integer(self.length()?)),
            Self::Array(items) => return Ok(Self::Integer(items.len() as i64)),
            Self::Byte(_) => "java.lang.Byte",
            Self::Short(_) => "java.lang.Short",
            Self::Integer(_) => "java.lang.Integer",
            Self::Long(_) => "java.lang.Long",
            Self::Big(_) => "java.math.BigInteger",
            Self::Single(_) => "java.lang.Float",
            Self::Real(_) => "java.lang.Double",
            Self::Bool(_) => "java.lang.Boolean",
            Self::Null if method => return Err(Failure(3,
                r#"java.lang.NullPointerException: Cannot invoke "Object.getClass()" because "val" is null"#.into()
            )),
            Self::Null => "",
        };
        let reason = if class.is_empty() {
            "argument is null".into()
        } else {
            format!("unsupported type : class {class}")
        };
        let location = ctx.location(span.start, span.end);
        Err(Failure(3, format!(
            "org.apache.commons.jexl2.JexlException: {location} size() : {reason}"
        )))
    }
    fn empty(&self) -> HtsResult<bool> {
        let items = match self {
            Self::Null => return Ok(true),
            Self::Text(s) => return Ok(s.is_empty()),
            Self::Array(items) if items.is_empty() => return Ok(true),
            Self::Array(items) => items,
            _ => return Ok(false),
        };
        // JEXL2 constructs primitive arrays only for homogeneous boxed
        // numeric elements. Its empty operator then casts to Object[].
        let primitive = |value: &Self| match value {
            Self::Byte(_) => Some('B'),
            Self::Short(_) => Some('S'),
            Self::Integer(_) => Some('I'),
            Self::Long(_) => Some('J'),
            Self::Single(_) => Some('F'),
            Self::Real(_) => Some('D'),
            _ => None,
        };
        if let Some(kind) = primitive(&items[0]) {
            if items[1..].iter().all(|item| primitive(item) == Some(kind)) {
                return Err(Failure(3, format!(
                    "java.lang.ClassCastException: class [{kind} cannot be cast to class [Ljava.lang.Object; ([{kind} and [Ljava.lang.Object; are in module java.base of loader 'bootstrap')"
                )));
            }
        }
        Ok(false)
    }
    fn scalar_string(&self) -> HtsResult<Cow<'_, str>> {
        Ok(match self {
            Self::Text(s) => Cow::Borrowed(s.as_ref()),
            Self::Big(n) => Cow::Owned(n.to_string()),
            Self::Byte(n) => Cow::Owned(n.to_string()),
            Self::Short(n) => Cow::Owned(n.to_string()),
            Self::Integer(n) | Self::Long(n) => Cow::Owned(n.to_string()),
            Self::Single(f) => Cow::Owned(double::floatToString(f.raw)),
            Self::Real(d) => Cow::Owned(double::toString(*d)),
            Self::Bool(b) => Cow::Borrowed(if *b { "true" } else { "false" }),
            _ => return Err(unsupported("JEXL scalar string conversion")),
        })
    }
    fn as_big(&self) -> HtsResult<Cow<'_, BigInt>> {
        match self {
            Self::Big(s) => return Ok(Cow::Borrowed(s.as_ref())),
            Self::Byte(n) => return Ok(Cow::Owned(BigInt::from(*n))),
            Self::Short(n) => return Ok(Cow::Owned(BigInt::from(*n))),
            Self::Integer(n) | Self::Long(n) => return Ok(Cow::Owned(BigInt::from(*n))),
            Self::Text(s) if s.bytes().all(|c| c <= b' ') => return Ok(Cow::Owned(BigInt::from(0))),
            Self::Units(s) => return Err(Self::invalid_decimal(s)),
            _ => (),
        }
        // BigInteger coercion parses the Java string rendering, including
        // the decimal point of a floating operand. It does not truncate.
        let text = self.scalar_string()?;
        let mut digits = text.strip_prefix(['+', '-']).unwrap_or(&text);
        if digits.contains(['+', '-']) {
            return Err(Failure(3, "java.lang.NumberFormatException: Illegal embedded sign character".into()));
        }
        if digits.is_empty() && !text.is_empty() {
            return Err(Failure(3, "java.lang.NumberFormatException: Zero length BigInteger".into()));
        }
        use ruhtsjdk::htsjdk::samtools::util::StringUtil;
        digits = digits.trim_start_matches(|c: char| {
            c == '0' || (!c.is_ascii() && StringUtil::fromHexDigit(c) == Ok(0))
        });
        if digits.is_empty() {
            return Ok(Cow::Owned(BigInt::from(0)));
        }
        let mut converted;
        let decimal = if digits.as_bytes().iter().all(u8::is_ascii_digit) {
            digits.as_bytes()
        } else {
            // Reject Rust-only digit separators. Java accepts BMP decimal
            // digits, and reports the first invalid group in the input.
            converted = Vec::with_capacity(digits.len());
            for c in digits.chars() {
                let d = StringUtil::fromHexDigit(c).ok().filter(|n| *n < 10)
                    .ok_or_else(|| Self::invalid_decimal(&JStr::from(text.as_ref())))?;
                converted.push(b'0' + d);
            }
            converted.as_slice()
        };
        let n = BigInt::parse_bytes(decimal, 10).ok_or_else(|| unsupported("JEXL decimal integer"))?;
        Ok(Cow::Owned(if text.starts_with('-') { -n } else { n }))
    }
    #[cold]
    fn invalid_decimal(text: &JStr) -> Failure {
        // BigInteger(String, 10) parses unsigned groups of nine UTF-16
        // units from the right, processing the shortest group first.
        use ruhtsjdk::htsjdk::samtools::util::StringUtil;
        let units = text.as_units();
        let mut digits = match units {
            [43 | 45, rest @ ..] => rest,
            _ => units,
        };
        if digits.iter().any(|&c| matches!(c, 43 | 45)) {
            return Failure(3, "java.lang.NumberFormatException: Illegal embedded sign character".into());
        }
        let digit = |c: u16| char::from_u32(u32::from(c))
            .and_then(|ch| StringUtil::fromHexDigit(ch).ok())
            .filter(|&d| d < 10);
        while digits.first().is_some_and(|&c| digit(c) == Some(0)) {
            digits = &digits[1..];
        }
        let Some(index) = digits.iter().position(|&c| digit(c).is_none()) else {
            return Failure(3, "java.lang.NumberFormatException: Zero length BigInteger".into());
        };
        let end = digits.len() - (digits.len() - index - 1) / 9 * 9;
        let group = JStr::from_slice(&digits[end.saturating_sub(9)..end]);
        let shown = diagnostic_text(&group);
        Failure(3, format!("java.lang.NumberFormatException: For input string: \"{shown}\""))
    }
    fn narrow_integer(&self, rhs: &Self, n: i64) -> Self {
        if i32::try_from(n).is_err() || matches!(self, Self::Long(_)) || matches!(rhs, Self::Long(_)) {
            Self::Long(n)
        } else {
            Self::Integer(n)
        }
    }
    fn floating_operand(&self) -> bool {
        match self {
            Self::Single(_) | Self::Real(_) => true,
            // JEXL2 selects the arithmetic conversion before inspecting
            // whether parsing will succeed. String comparisons stay lexical.
            Self::Text(s) => s.contains(['.', 'e', 'E']),
            Self::Units(s) => s.as_units().iter().any(|&c| matches!(c, 46 | 69 | 101)),
            _ => false,
        }
    }
    fn floating_pair(&self, rhs: &Self) -> Option<HtsResult<(f64, f64)>> {
        (self.floating_operand() || rhs.floating_operand())
            .then(|| Ok((self.real()?, rhs.real()?)))
    }
    fn arithmetic(
        &self,
        rhs: &Self,
        op: &str,
        span: SourceSpan,
        ctx: &GATKReadJexlContext<'_>,
    ) -> HtsResult<Self> {
        let error = || span.arithmetic_error(ctx, op, None);
        if op == "+" && (matches!(self, Self::Units(_)) || matches!(rhs, Self::Units(_))) {
            // An unpaired surrogate cannot occur in a number.
            return self.concatenate(rhs);
        }
        if let Some(pair) = self.floating_pair(rhs) {
            let (x, y) = match pair {
                Ok(values) => values,
                Err(_) if op == "+" => return self.concatenate(rhs),
                Err(e) => return Err(e),
            };
            if y == 0.0 && matches!(op, "/" | "%") {
                return Err(error());
            }
            return Ok(Self::Real(match op {
                "+" => x + y,
                "-" => x - y,
                "*" => x * y,
                "/" => x / y,
                _ => x % y,
            }));
        }

        // Ordinary integer tag arithmetic needs no BigInteger allocation.
        // A BigInteger operand prevents narrowing, even after cancellation.
        let promoted = matches!(self, Self::Big(_)) || matches!(rhs, Self::Big(_));
        if !promoted {
            if let (Ok(x), Ok(y)) = (self.small_integer(), rhs.small_integer()) {
                let n = match op {
                    "+" => x.checked_add(y),
                    "-" => x.checked_sub(y),
                    "*" => x.checked_mul(y),
                    "/" if y != 0 => x.checked_div(y),
                    "%" if y > 0 => Some(x.rem_euclid(y)),
                    _ => return Err(error()),
                };
                if let Some(n) = n {
                    return Ok(self.narrow_integer(rhs, n));
                }
            }
        }

        // Keep the first conversion failure. Only addition falls back to
        // string concatenation when a numeric conversion fails.
        let pair = self.as_big().and_then(|x| rhs.as_big().map(|y| (x, y)));
        let (x, y) = match pair {
            Ok(values) => values,
            Err(_) if op == "+" => return self.concatenate(rhs),
            Err(e) => return Err(e),
        };
        let (x, y) = (x.as_ref(), y.as_ref());
        let result = match op {
            "+" => x + y,
            "-" => x - y,
            "*" => x * y,
            "/" if y.sign() != Sign::NoSign => x / y,
            "%" if y.sign() == Sign::Plus => {
                // BigInteger.mod always yields a nonnegative residue.
                let r = x % y;
                if r.sign() == Sign::Minus { r + y } else { r }
            }
            _ => return Err(error()),
        };
        if !promoted {
            if let Ok(n) = i64::try_from(&result) {
                return Ok(self.narrow_integer(rhs, n));
            }
        }
        Ok(Self::Big(Cow::Owned(result)))
    }
    fn concatenate(&self, rhs: &Self) -> HtsResult<Self> {
        if matches!(self, Self::Units(_)) || matches!(rhs, Self::Units(_)) {
            // A pair of isolated surrogates can become a single valid
            // character only after joining. Do not encode them separately.
            let mut joined = JStr::new();
            for item in [self, rhs] {
                match item {
                    Self::Units(s) => joined.push_jstr(s),
                    _ => joined.push_str(&item.scalar_string()?),
                }
            }
            return Ok(Self::from_utf16(joined));
        }
        let mut joined = self.scalar_string()?.into_owned();
        joined.push_str(&rhs.scalar_string()?);
        Ok(Self::Text(Cow::Owned(joined)))
    }
    fn compare(&self, rhs: &Self) -> HtsResult<Ordering> {
        match (self, rhs) {
            (Self::Big(_), _) | (_, Self::Big(_)) => {
                let (x, y) = (self.as_big()?, rhs.as_big()?);
                Ok(x.as_ref().cmp(y.as_ref()))
            }
            (Self::Single(_) | Self::Real(_), _) | (_, Self::Single(_) | Self::Real(_)) => {
                let (x, y) = (self.real()?, rhs.real()?);
                Ok(x.partial_cmp(&y)
                    .unwrap_or_else(|| y.is_nan().cmp(&x.is_nan())))
            }
            (Self::Byte(_) | Self::Short(_) | Self::Integer(_) | Self::Long(_), _)
            | (_, Self::Byte(_) | Self::Short(_) | Self::Integer(_) | Self::Long(_)) => {
                Ok(self.long()?.cmp(&rhs.long()?))
            }
            (Self::Bool(x), Self::Bool(y)) => Ok(x.cmp(y)),
            (Self::Text(x), Self::Text(y)) => Ok(x.encode_utf16().cmp(y.encode_utf16())),
            (Self::Text(s), Self::Bool(_)) => Ok(s.encode_utf16().cmp(rhs.scalar_string()?.encode_utf16())),
            (Self::Units(s), Self::Bool(_)) => {
                Ok(s.as_units().iter().copied().cmp(rhs.scalar_string()?.encode_utf16()))
            }
            (Self::Bool(_), Self::Text(_) | Self::Units(_)) => Ok(rhs.compare(self)?.reverse()),
            (Self::Units(_), Self::Units(_) | Self::Text(_)) | (Self::Text(_), Self::Units(_)) => {
                Ok(self.units()?.cmp(&rhs.units()?))
            }
            _ => Err(unsupported("JEXL comparison operands")),
        }
    }
    fn compare_op(&self, op: &str, rhs: &Self) -> HtsResult<bool> {
        let equality = matches!(op, "==" | "!=");
        if matches!(self, Self::Null) || matches!(rhs, Self::Null) {
            let both = matches!((self, rhs), (Self::Null, Self::Null));
            return Ok(match op {
                "!=" => !both,
                "==" | "<=" | ">=" => both,
                _ => false,
            });
        }
        if equality && (matches!(self, Self::Bool(_)) || matches!(rhs, Self::Bool(_))) {
            return Ok((self.truth() == rhs.truth()) ^ (op == "!="));
        }
        let ord = self.compare(rhs)?;
        Ok(match op {
            "==" => ord.is_eq(),
            "!=" => !ord.is_eq(),
            "<" => ord.is_lt(),
            "<=" => ord.is_le(),
            ">" => ord.is_gt(),
            ">=" => ord.is_ge(),
            _ => return Err(unsupported("JEXL comparison")),
        })
    }
}

struct Expression<'a> {
    source: &'a str,
    root: Node<'a>,
}
type Child<'a> = Box<Node<'a>>;
type CachedPattern = OnceLock<JResult<Box<Pattern>>>;
#[derive(Clone, Copy)]
struct SourceSpan {
    start: usize,
    end: usize,
}
struct IndexKey<'a> {
    expr: Node<'a>,
    span: SourceSpan,
    kind: IndexKind,
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum IndexKind {
    IntLiteral,
    OtherNumber,
    Computed,
}
impl SourceSpan {
    #[cold]
    fn missing_method(self, ctx: &GATKReadJexlContext<'_>, name: &str) -> Failure {
        let position = ctx.location(self.start, self.end);
        Failure(3, format!(
            "org.apache.commons.jexl2.JexlException$Method: {position} unknown, ambiguous or inaccessible method {name}"
        ))
    }
    #[cold]
    fn bitwise_null(self, ctx: &GATKReadJexlContext<'_>, op: &str) -> Failure {
        let position = ctx.location(self.start, self.end);
        Failure(3, format!(
            "org.apache.commons.jexl2.JexlException: {position} {op} error caused by null operand"
        ))
    }
    #[cold]
    fn method_error(self, ctx: &GATKReadJexlContext<'_>) -> Failure {
        let position = ctx.location(self.start, self.end);
        Failure(3, format!("org.apache.commons.jexl2.JexlException: {position} method invocation error"))
    }
    #[cold]
    fn arithmetic_error(
        self,
        ctx: &GATKReadJexlContext<'_>,
        op: &str,
        null: Option<(SourceSpan, bool)>,
    ) -> Failure {
        let name = match op {
            "+" | "-" => "+/-",
            "/" => "divide",
            "&&" | "||" => "boolean coercion",
            _ => op,
        };
        let (span, suffix) = if let Some((operator, left)) = null {
            // In JEXL2 the second AST child of an additive expression
            // is its operator. Other binary nodes store the right operand.
            let cause = if left {
                Self { start: self.start, end: ctx.source[..operator.start].trim_end().len() }
            } else if matches!(op, "+" | "-") {
                operator
            } else {
                Self {
                    start: ctx.source.len() - ctx.source[operator.end..].trim_start().len(),
                    end: self.end,
                }
            };
            (cause, " caused by null operand")
        } else {
            (self, "")
        };
        let position = ctx.location(span.start, span.end);
        Failure(3, format!("org.apache.commons.jexl2.JexlException: {position} {name} error{suffix}"))
    }
}
enum RegexCall {
    Operator { invert: bool, span: SourceSpan },
    Method(SourceSpan),
}
enum PatternSource<'a> {
    Literal(Value<'a>, Option<CachedPattern>),
    Dynamic(Child<'a>),
}
enum Node<'a> {
    Tag(TagRef<'a>),
    Accessor(RecordAccessor),
    Literal(Value<'a>),
    Array(Vec<Node<'a>>),
    Index(Child<'a>, Vec<IndexKey<'a>>),
    Unary(&'a str, Child<'a>, SourceSpan),
    Size(Child<'a>, SourceSpan),
    Binary(&'a str, Child<'a>, Child<'a>, SourceSpan, SourceSpan),
    Conditional(Child<'a>, Option<Child<'a>>, Child<'a>),
    Method(Child<'a>, &'a str, Option<Child<'a>>, Option<Child<'a>>, SourceSpan),
    IgnoreCaseLiteral(Child<'a>, Cow<'a, str>, CachedPattern, SourceSpan),
    Pattern(Child<'a>, PatternSource<'a>, RegexCall),
}

/// Only a literal right operand has a stable pattern across records.
fn equalsIgnoreCase(left: &str, right: &str, cache: Option<&CachedPattern>) -> HtsResult<bool> {
    if left.is_ascii() && right.is_ascii() {
        return Ok(left.eq_ignore_ascii_case(right));
    }
    if let Some(same) = JStr::from(left).equalsIgnoreCase(Some(&JStr::from(right))) {
        return Ok(same);
    }

    // JStr has already compared UTF-16 lengths. For complete Unicode scalars,
    // the pinned JDK Pattern implementation with both i and u enabled uses
    // the same simple lower(upper(cp)) mapping as Java equalsIgnoreCase.
    // Hex-escape every scalar to keep regex metacharacters literal.
    let transient = OnceLock::new();
    let compiled = cache.unwrap_or(&transient);
    let pattern = compiled
        .get_or_init(|| {
            use std::fmt::Write;
            let mut source = String::from("(?iu)");
            for ch in right.chars() {
                write!(&mut source, r"\x{{{:x}}}", u32::from(ch)).expect("writing to a String");
            }
            Pattern::compile(&source).map(Box::new)
        })
        .as_ref()
        .map_err(|e| Failure(3, e.to_string()))?;
    pattern
        .matches(left)
        .map(|groups| groups.is_some())
        .map_err(|e| Failure(3, e.to_string()))
}

fn equalsIgnoreCaseUnits(left: &JStr, right: &JStr) -> HtsResult<bool> {
    if let Some(same) = left.equalsIgnoreCase(Some(right)) {
        return Ok(same);
    }
    // Java case folding compares individual code points. A lone code
    // unit has no case mapping and must agree exactly at the same offset.
    // Collect only differing scalar pairs for one existing Unicode match.
    let mut a = char::decode_utf16(left.as_units().iter().copied());
    let mut b = char::decode_utf16(right.as_units().iter().copied());
    let (mut x, mut y) = (String::new(), String::new());
    loop {
        match (a.next(), b.next()) {
            (Some(Ok(l)), Some(Ok(r))) if l.len_utf16() == r.len_utf16() => {
                if l != r {
                    x.push(l);
                    y.push(r);
                }
            }
            (Some(Err(l)), Some(Err(r))) if l.unpaired_surrogate() == r.unpaired_surrogate() => (),
            (None, None) => return equalsIgnoreCase(&x, &y, None),
            _ => return Ok(false),
        }
    }
}

impl<'a> Node<'a> {
    fn integer_literal(&self) -> bool {
        let literal = match self {
            Self::Unary("-", arg, _) => arg.as_ref(),
            other => other,
        };
        matches!(literal, Self::Literal(Value::Integer(_) | Value::Long(_) | Value::Big(_)))
    }

    // Classify only direct operands when building the tree. In particular,
    // two tags must still compare lexically, and a string or Boolean
    // operation must still observe the exact text (including "0").
    fn integer_tag(&mut self, other: &Self) {
        if let Self::Tag(tag) = self {
            tag.integer_operand = other.integer_literal();
        }
    }

    fn regex(subject: Self, pattern: Self, call: RegexCall) -> Self {
        let source = match pattern {
            Self::Literal(raw @ (Value::Text(_) | Value::Units(_))) => {
                match raw.into_plain_pattern() {
                    Ok(literal) => PatternSource::Literal(literal, None),
                    Err(regex) => PatternSource::Literal(regex, Some(OnceLock::new())),
                }
            }
            other => PatternSource::Dynamic(Box::new(other)),
        };
        Self::Pattern(Box::new(subject), source, call)
    }

    // A direct reference in a ternary expression or at the start of a method
    // chain can be null. A failed conversion or illegal name still throws.
    fn reference<'s>(&'s self, ctx: &GATKReadJexlContext<'s>) -> HtsResult<Value<'s>> {
        match self {
            Self::Tag(tag) => ctx.lookup(*tag),
            Self::Index(target, keys) => target.index(ctx, keys, true),
            _ => self.evaluate(ctx),
        }
    }

    fn index<'s>(
        &'s self,
        ctx: &GATKReadJexlContext<'s>,
        keys: &'s [IndexKey<'a>],
        conditional: bool,
    ) -> HtsResult<Value<'s>> {
        use Value::*;
        // ASTArrayAccess visits the target first, then each key, even
        // after a null result. A direct reference in a ternary can be null.
        let mut receiver = if conditional { self.reference(ctx)? } else { self.evaluate(ctx)? };
        for key in keys {
            let index = if conditional { key.expr.reference(ctx)? } else { key.expr.evaluate(ctx)? };
            receiver = match (receiver, index) {
                // ASTNumberLiteral checks the requested type, not the
                // promoted runtime type. An unsuffixed integer can overflow
                // to Long but still indexes, unlike an explicit L suffix.
                (_, value) if key.kind == IndexKind::OtherNumber => value,
                (Null, value) if key.kind == IndexKind::IntLiteral => value,
                (Null, _) => {
                    let loc = ctx.location(key.span.start, key.span.end);
                    return Err(Failure(3, format!(
                        "org.apache.commons.jexl2.JexlException: {loc} object is null"
                    )));
                }
                (Array(mut items), index) => {
                    // The list executor narrows Numbers via intValue().
                    // A string key instead goes through Integer.parseInt.
                    let i = match &index {
                        Byte(_) | Short(_) | Integer(_) | Long(_) | Single(_) | Real(_) | Big(_) => {
                            Some(index.int_value()?)
                        }
                        Text(s) => ruhtsjdk::htsjdk::samtools::util::FormatUtil::new()
                            .parseInt(s).ok(),
                        Null | Bool(_) | Units(_) => None,
                        _ => return Err(unsupported("JEXL array index type")),
                    };
                    match i {
                        Some(i) if i >= 0 && (i as usize) < items.len() => items.swap_remove(i as usize),
                        Some(_) => {
                            let loc = ctx.location(key.span.start, key.span.end);
                            let name = index.scalar_string()?;
                            return Err(Failure(3, format!(
                                "org.apache.commons.jexl2.JexlException$Property: {loc} inaccessible or unknown property {name}"
                            )));
                        }
                        None => Null,
                    }
                }
                // Strings have no character access through JEXL subscripts.
                // Limit readable properties to pure string predicates.
                (value @ (Text(_) | Units(_)), Text(name)) => match name.as_ref() {
                    "empty" | "Empty" => Bool(matches!(value, Text(s) if s.is_empty())),
                    "blank" | "Blank" => Bool(value.string_blank()),
                    "class" | "Class" | "bytes" | "Bytes" => return Err(unsupported("JEXL object property")),
                    _ => Null,
                },
                (_, Text(_) | Array(_)) => return Err(unsupported("JEXL object property")),
                _ => Null,
            };
        }
        Ok(receiver)
    }

    fn receiver<'s>(
        &'s self,
        ctx: &GATKReadJexlContext<'s>,
        span: SourceSpan,
    ) -> HtsResult<Value<'s>> {
        // Only a direct missing variable may be a null method receiver.
        // A missing key or target inside an index fails during evaluation.
        let value = match self {
            Self::Tag(tag) => ctx.lookup(*tag)?,
            _ => self.evaluate(ctx)?,
        };
        if matches!(value, Value::Null) {
            let location = ctx.location(span.start, span.end);
            return Err(Failure(3, format!(
                "org.apache.commons.jexl2.JexlException: {location} attempting to call method on null"
            )));
        }
        Ok(value)
    }

    fn evaluate<'s>(&'s self, ctx: &GATKReadJexlContext<'s>) -> HtsResult<Value<'s>> {
        use Value::*;
        match self {
            Self::Tag(tag) => ctx.get(*tag),
            Self::Accessor(accessor) => accessor.read(ctx),
            Self::Literal(v) => Ok(match v {
                Text(x) => Text(Cow::Borrowed(x.as_ref())),
                Units(x) => Units(Cow::Borrowed(x.as_ref())),
                Big(n) => Big(Cow::Borrowed(n.as_ref())),
                value => value.clone(),
            }),
            Self::Array(items) => {
                // Array literals evaluate their elements left-to-right,
                // including elements not selected by a subsequent index.
                let values = items.iter().map(|item| item.evaluate(ctx))
                    .collect::<HtsResult<Vec<_>>>()?;
                Ok(Array(values))
            }
            Self::Index(target, keys) => target.index(ctx, keys, false),
            Self::Size(arg, span) => arg.evaluate(ctx)?.size(*span, ctx, false),
            Self::Unary(op, arg, operand) => {
                let v = arg.evaluate(ctx)?;
                Ok(match *op {
                    "!" if matches!(v, Null) => {
                        return Err(Failure(3, "java.lang.ArithmeticException: jexl.null".into()));
                    }
                    "!" => Bool(!v.truth()),
                    "~" if matches!(v, Null) => return Err(operand.bitwise_null(ctx, op)),
                    "~" => Long(!v.bit_operand()?),
                    "-" => match v {
                        Single(x) => Single(FloatLiteral { raw: -x.raw, as_double: -x.as_double }),
                        Real(x) => Real(-x),
                        Big(n) => Big(Cow::Owned(-n.into_owned())),
                        Byte(i) => Byte(i.wrapping_neg()),
                        Short(i) => Short(i.wrapping_neg()),
                        Integer(i) => Integer(i64::from((i as i32).wrapping_neg())),
                        Long(i) => Long(i.wrapping_neg()),
                        Bool(b) => Bool(!b),
                        _ => return Err(operand.arithmetic_error(ctx, "arithmetic", None)),
                    },
                    "empty" => Bool(v.empty()?),
                    _ => return Err(unsupported("JEXL unary operator")),
                })
            }
            Self::Conditional(test, yes, no) => {
                let value = test.reference(ctx)?;
                if !value.truth() {
                    return no.reference(ctx);
                }
                // The compact ?: form returns the original value on a
                // truthy left side. Do not repeat a lookup or coerce to Bool.
                match yes {
                    Some(yes) => yes.reference(ctx),
                    None => Ok(value),
                }
            }
            Self::Binary("=", _, right, ..) => {
                right.evaluate(ctx)?;
                Err(ctx.set())
            }
            Self::Binary(op, left, right, span, operator) => {
                let a = left.evaluate(ctx)?;
                if matches!(*op, "&&" | "||") {
                    // Conditional tests accept null. Strict logical operators
                    // report the first null they actually evaluate instead.
                    if matches!(a, Null) {
                        return Err(span.arithmetic_error(ctx, op, Some((*operator, true))));
                    }
                    let first = a.truth();
                    if first == (*op == "||") {
                        return Ok(Bool(first));
                    }
                    let b = right.evaluate(ctx)?;
                    if matches!(b, Null) {
                        return Err(span.arithmetic_error(ctx, op, Some((*operator, false))));
                    }
                    return Ok(Bool(b.truth()));
                }
                let b = right.evaluate(ctx)?;
                if matches!(*op, "&" | "|" | "^") {
                    // Both child expressions are evaluated before either
                    // numeric conversion. Only && and || short-circuit.
                    if matches!(a, Null) {
                        return Err(span.bitwise_null(ctx, op));
                    }
                    let x = a.bit_operand()?;
                    if matches!(b, Null) {
                        return Err(span.bitwise_null(ctx, op));
                    }
                    let y = b.bit_operand()?;
                    return Ok(Long(match *op {
                        "&" => x & y,
                        "|" => x | y,
                        _ => x ^ y,
                    }));
                }
                if matches!(*op, "+" | "-" | "*" | "/" | "%") {
                    // Comparisons and floating arithmetic accept booleans,
                    // but JEXL2 integer arithmetic converts left to right
                    // through BigInteger. Boolean conversion there fails.
                    if (matches!(a, Bool(_)) || matches!(b, Bool(_)))
                        && !matches!(a, Null) && !a.floating_operand() && !b.floating_operand()
                    {
                        if matches!(a, Text(_) | Units(_)) {
                            if let Err(e) = a.as_big() {
                                return if *op == "+" { a.concatenate(&b) } else { Err(e) };
                            }
                        }
                        return Err(span.arithmetic_error(ctx, op, None));
                    }
                    if matches!(a, Null) || matches!(b, Null) {
                        // Non-additive operators convert a non-null left
                        // operand first. A bad number wins over null on the
                        // right. Addition instead attempts concatenation.
                        if *op != "+" && matches!(a, Text(_) | Units(_)) {
                            if a.floating_operand() {
                                a.real()?;
                            } else {
                                a.as_big()?;
                            }
                        }
                        return Err(span.arithmetic_error(ctx, op, Some((*operator, matches!(a, Null)))));
                    }
                    return a.arithmetic(&b, op, *span, ctx);
                }
                // Ordering a Boolean against BigInteger attempts an invalid
                // integer coercion. Equality instead compares truth values.
                if !matches!(*op, "==" | "!=")
                    && matches!((&a, &b), (Big(_), Bool(_)) | (Bool(_), Big(_)))
                {
                    return Err(span.arithmetic_error(ctx, op, None));
                }
                Ok(Bool(a.compare_op(op, &b)?))
            }
            Self::Method(target, "size", None, None, span) => {
                target.reference(ctx)?.size(*span, ctx, true)
            }
            Self::Method(target, name, arg, last, span) => {
                let value = target.receiver(ctx, *span)?;
                let Some(arg) = arg else {
                    return value.scalar_method(name, *span, ctx);
                };
                let arg = arg.evaluate(ctx)?;
                if last.is_some() || matches!(*name, "substring" | "indexOf" | "lastIndexOf") {
                    let last = last.as_ref().map(|expr| expr.evaluate(ctx)).transpose()?;
                    return value.string_range(name, &arg, last.as_ref(), *span, ctx);
                }
                if *name == "equals" && !matches!(value, Array(_)) {
                    return Ok(Bool(value.boxed_equals(&arg)));
                }
                if *name == "contains" {
                    if let Array(items) = &value {
                        return Ok(Bool(items.iter().any(|item| item.boxed_equals(&arg))));
                    }
                }
                if !matches!(value, Text(_) | Units(_)) {
                    return Err(span.missing_method(ctx, name));
                }
                if *name == "equalsIgnoreCase" && matches!(arg, Null) {
                    return Ok(Bool(false));
                }
                if matches!(arg, Null) && matches!(*name, "contains" | "contentEquals" | "startsWith" | "endsWith") {
                    return Err(span.method_error(ctx));
                }
                if !matches!(arg, Text(_) | Units(_)) {
                    return Err(span.missing_method(ctx, name));
                }
                if matches!(value, Units(_)) || matches!(arg, Units(_)) {
                    let (s, t) = (value.units()?, arg.units()?);
                    return Ok(Bool(match *name {
                        "contentEquals" => s == t,
                        "contains" => s.contains(&t),
                        "startsWith" => s.startsWith(&t),
                        "endsWith" => s.endsWith(&t),
                        "equalsIgnoreCase" => equalsIgnoreCaseUnits(&s, &t)?,
                        _ => return Err(unsupported("JEXL string method")),
                    }));
                }
                let s = value.text()?;
                let t = arg.text()?;
                Ok(Bool(match *name {
                    "contentEquals" => s == t,
                    "contains" => s.contains(t),
                    "startsWith" => s.starts_with(t),
                    "endsWith" => s.ends_with(t),
                    "equalsIgnoreCase" => equalsIgnoreCase(s, t, None)?,
                    _ => return Err(unsupported("JEXL string method")),
                }))
            }
            Self::IgnoreCaseLiteral(target, text, compiled, span) => {
                let v = target.receiver(ctx, *span)?;
                if !matches!(v, Text(_) | Units(_)) {
                    return Err(span.missing_method(ctx, "equalsIgnoreCase"));
                }
                if matches!(v, Units(_)) {
                    // A case mapping cannot turn a lone unit into valid UTF-16.
                    return Ok(Bool(false));
                }
                Ok(Bool(equalsIgnoreCase(v.text()?, text, Some(compiled))?))
            }
            Self::Pattern(target, source, call) => {
                let v = match call {
                    RegexCall::Method(span) => target.receiver(ctx, *span)?,
                    RegexCall::Operator { .. } => target.evaluate(ctx)?,
                };
                let invert = matches!(call, RegexCall::Operator { invert: true, .. });
                // Evaluate a variable or subexpression only after its
                // receiver. Never reuse a read's pattern on another read.
                let transient;
                let compiled = match source {
                    PatternSource::Literal(raw, cache) => {
                        if let RegexCall::Method(span) = call {
                            if !matches!(v, Text(_) | Units(_)) {
                                return Err(span.missing_method(ctx, "matches"));
                            }
                        } else if matches!(v, Null) {
                            // A null subject cannot match a String. Even an
                            // invalid regex is not compiled in this case.
                            return Ok(Bool(invert));
                        }
                        let Some(cache) = cache else {
                            return Ok(Bool(v.matches_plain(raw)? ^ invert));
                        };
                        if let Text(pattern) = raw {
                            cache.get_or_init(|| Pattern::compile(pattern).map(Box::new))
                        } else if let Some(compiled) = cache.get() {
                            compiled
                        } else {
                            let result = raw.compile_pattern()?;
                            cache.get_or_init(|| result)
                        }
                    }
                    PatternSource::Dynamic(expr) => {
                        let value = expr.evaluate(ctx)?;
                        match call {
                            RegexCall::Method(span) => {
                                // The argument is evaluated before method
                                // resolution, even on a non-String receiver.
                                if !matches!(v, Text(_) | Units(_))
                                    || !matches!(value, Text(_) | Units(_) | Null)
                                {
                                    return Err(span.missing_method(ctx, "matches"));
                                }
                                if matches!(value, Null) {
                                    return Err(span.method_error(ctx));
                                }
                            }
                            RegexCall::Operator { span, .. } => match &value {
                                Null => {
                                    let op = if invert { "!~" } else { "=~" };
                                    return Err(span.arithmetic_error(ctx, op, None));
                                }
                                // JEXL2 tests array membership with boxed
                                // equals. A scalar right operand instead
                                // uses the coercions of the == operator.
                                Array(items) => {
                                    let found = items.iter().any(|item| item.boxed_equals(&v));
                                    return Ok(Bool(found ^ invert));
                                }
                                Text(_) | Units(_) if matches!(v, Null) => return Ok(Bool(invert)),
                                Text(_) | Units(_) => (),
                                Integer(_) | Long(_) if matches!(v, Array(_)) => {
                                    let op = if invert { "!~" } else { "=~" };
                                    return Err(span.arithmetic_error(ctx, op, None));
                                }
                                _ => return Ok(Bool(v.compare_op("==", &value)? ^ invert)),
                            },
                        }
                        let regex = match value.into_plain_pattern() {
                            Ok(literal) => return Ok(Bool(v.matches_plain(&literal)? ^ invert)),
                            Err(regex) => regex,
                        };
                        transient = regex.compile_pattern()?;
                        &transient
                    }
                };
                let re = compiled
                    .as_ref()
                    .map_err(|e| {
                        // A direct =~ or !~ exposes PatternSyntaxException.
                        // Invoking String.matches wraps it at the method
                        // call. A failing receiver remains outside this path.
                        if let RegexCall::Method(span) = call {
                            if e.class == "java.util.regex.PatternSyntaxException" {
                                return span.method_error(ctx);
                            }
                        }
                        Failure(3, e.to_string())
                    })?;
                let yes = re
                    .matches(&v.regex_subject()?)
                    .map_err(|e| Failure(3, e.to_string()))?
                    .is_some();
                Ok(Bool(yes ^ invert))
            }
        }
    }
}

struct Parser<'a> {
    src: &'a str,
    original: &'a str,
    at: usize,
    nodes: usize,
    last_token: usize,
    record: bool,
}

// The JDK UTF-8 encoder replaces an isolated surrogate with an ASCII '?'.
// This conversion is only suitable when writing a diagnostic.
fn diagnostic_text(s: &JStr) -> String {
    char::decode_utf16(s.as_units().iter().copied())
        .map(|c| c.unwrap_or('?'))
        .collect()
}
impl<'a> Expression<'a> {
    fn compile(raw: &'a str) -> HtsResult<Self> {
        Self::parse_source(raw, false)
    }

    fn parse_source(raw: &'a str, record: bool) -> HtsResult<Self> {
        // JexlEngine.cleanExpression strips U+0020 only. A trailing tab
        // still affects the token position, and a non-breaking space is
        // not legal whitespace in an expression. Diagnostics quote raw.
        let clean = raw.trim_matches(' ');
        let source = match clean.trim_end_matches([' ', '\t', '\r', '\n']).strip_suffix(';') {
            Some(x) => x.trim_end_matches(';').trim_end_matches(' '),
            None => clean,
        };
        let mut p = Parser { original: raw, record, ..Parser::new(source, 0) };
        p.space();
        let root = if p.at == source.len() {
            Node::Literal(Value::Null)
        } else {
            p.parse(0, 0)?
        };
        p.space();
        if p.at != source.len() {
            if p.rest().starts_with(char::is_whitespace)
                || (p.record && p.rest().starts_with(['@', '#', '\\']))
            {
                return Err(p.error(true));
            }
            // JEXL2 lexes e.g. 1e2 as an integer followed by an identifier
            // and 08 as two integers. The parser first finishes the second
            // expression, then reports ambiguity at its *last* token.
            if p.rest().starts_with(|c: char| c.is_ascii_alphanumeric() || matches!(c, '_' | '$' | '['))
            {
                p.parse(0, 0)?;
                p.space();
                if p.at == source.len()
                    || p.rest().starts_with(|c: char| c.is_ascii_alphanumeric() || matches!(c, '_' | '$' | '['))
                {
                    let (line, column) = Parser::position(&source[..p.last_token], true);
                    return Err(Parser::diagnostic(
                        false,
                        "Ambiguous statement, missing ';' between expressions",
                        source[p.last_token..p.at].trim_end_matches([' ', '\t', '\r', '\n']),
                        line,
                        column,
                    ));
                }
            }
            return Err(unsupported("JEXL syntax after expression"));
        }
        Ok(Self { source, root })
    }
}
impl<'a> Parser<'a> {
    const UNARY_PRECEDENCE: u8 = 12;

    fn new(src: &'a str, at: usize) -> Self {
        Self { src, original: src, at, nodes: 0, last_token: at, record: false }
    }

    /// Reuse the lexer on the original tokens so explicit parentheses are
    /// retained. Source positions identify the failing occurrence even when
    /// the same name appears earlier in a literal or a skipped branch.
    #[cold]
    fn debug(src: &'a str, start: usize, end: usize) -> Option<(String, usize, usize)> {
        let mut p = Self::new(src, 0);
        let mut out = String::with_capacity(src.len());
        let (mut from, mut to) = (None, None);
        let mut close_after = Vec::new();
        let mut array_literals = Vec::new();
        let mut operand = true;
        loop {
            p.space();
            let Some(c) = p.rest().chars().next() else { break };
            if p.at == start {
                from = Some(out.len());
            }
            match c {
                '(' | ')' => {
                    p.at += 1;
                    out.push(c);
                    operand = c == '(';
                }
                '[' => {
                    p.at += 1;
                    array_literals.push(operand);
                    out.push_str(if operand { "[ " } else { "[" });
                    operand = true;
                }
                ']' => {
                    p.at += 1;
                    out.push_str(if array_literals.pop()? { " ]" } else { "]" });
                    operand = false;
                }
                ',' => {
                    p.at += 1;
                    out.push_str(", ");
                    operand = true;
                }
                ':' => {
                    p.at += 1;
                    out.push_str(" : ");
                    operand = true;
                }
                _ if !operand => {
                    let (op, _) = p.operator()?;
                    if matches!(op, "." | "?:") {
                        out.push_str(op);
                    } else if op == "?" {
                        out.push_str("? ");
                    } else {
                        out.push(' ');
                        out.push_str(op);
                        out.push(' ');
                    }
                    operand = true;
                }
                '!' | '-' | '~' => {
                    p.at += 1;
                    out.push(c);
                    if c != '!' {
                        // The JEXL debugger wraps method chains under minus
                        // and complement, leaving explicit parentheses alone.
                        let mut arg = Self::new(src, p.at);
                        let expr = arg.parse(Self::UNARY_PRECEDENCE, 0).ok()?;
                        let end = src[..arg.at].trim_end().len();
                        let call = match expr {
                            Node::Method(_, _, _, _, span)
                            | Node::IgnoreCaseLiteral(_, _, _, span)
                            | Node::Pattern(_, _, RegexCall::Method(span)) => Some(span.end),
                            _ => None,
                        };
                        if call == Some(end) {
                            close_after.push(end);
                            out.push('(');
                        }
                    }
                }
                '"' | '\'' => {
                    let text = match p.string(c).ok()? {
                        Value::Text(s) => s,
                        Value::Units(s) => Cow::Owned(diagnostic_text(&s)),
                        _ => return None,
                    };
                    out.push('\'');
                    for ch in text.chars() {
                        if ch == '\'' {
                            out.push('\\');
                        }
                        out.push(ch);
                    }
                    out.push('\'');
                    operand = false;
                }
                '0'..='9' => {
                    let at = p.at;
                    p.number().ok()?;
                    out.push_str(&src[at..p.at]);
                    operand = false;
                }
                _ => match p.word() {
                    "" => return None,
                    "not" => out.push('!'),
                    name @ ("empty" | "size") => {
                        out.push_str(name);
                        p.space();
                        if !p.rest().starts_with('(') {
                            // Debugger renders "empty XZ" as "empty(XZ)".
                            // The unary operand may include a method chain.
                            let mut arg = Self::new(src, p.at);
                            arg.parse(Self::UNARY_PRECEDENCE, 0).ok()?;
                            close_after.push(src[..arg.at].trim_end().len());
                            out.push('(');
                        }
                    }
                    name => {
                        out.push_str(name);
                        operand = false;
                    }
                },
            }
            if p.at == end {
                to = Some(out.len());
            }
            while close_after.last() == Some(&p.at) {
                close_after.pop();
                out.push(')');
            }
        }
        Some((out, from?, to?))
    }

    #[cold]
    fn diagnostic(lexical: bool, detail: &str, token: &str, line: usize, col: usize) -> Failure {
        let (kind, name) = if lexical {
            ("Tokenization", "tokenization")
        } else {
            ("Parsing", "parsing")
        };
        // JexlException.parserError uses the one-based Java column to
        // select a UTF-16 window, with a wider window at the left edge.
        let units = JStr::from(detail);
        let context = if units.length() < 10 {
            format!("in '{detail}'")
        } else {
            let start = col.saturating_sub(5);
            let end = (col + if col < 5 { 10 } else { 5 }).min(units.as_units().len());
            let window = match units.substring_range(start as i32, end as i32) {
                Ok(s) => s,
                Err(e) => return Failure(3, e.to_string()),
            };
            let text = diagnostic_text(&window);
            format!("near '... {text} ...'")
        };
        Failure(3, format!(
            "org.apache.commons.jexl2.JexlException${kind}: {token}@{line}:{col} {name} error {context}"
        ))
    }

    #[cold]
    fn position(prefix: &str, next: bool) -> (usize, usize) {
        // JavaCC assigns the newline itself to the preceding line.
        let (mut line, mut col, mut previous) = (1, 0, '\0');
        for c in prefix.chars().chain(next.then_some(' ')) {
            if previous == '\n' || (previous == '\r' && c != '\n') {
                line += 1;
                col = 0;
            }
            col += if c == '\t' { 8 - col % 8 } else { c.len_utf16() };
            previous = c;
        }
        (line, col)
    }

    fn error(&self, lexical: bool) -> Failure {
        let (line, col) = Self::position(&self.src[..self.at], lexical || self.at != self.src.len());
        Self::diagnostic(lexical, self.original, "", line, col)
    }
    fn rest(&self) -> &'a str {
        &self.src[self.at..]
    }
    fn space(&mut self) {
        loop {
            let rest = self.rest().trim_start_matches([' ', '\t', '\r', '\n']);
            self.at = self.src.len() - rest.len();
            // Only consume comments between tokens. Both comment markers
            // remain literal inside quoted strings and regular expressions.
            if !(rest.starts_with("##") || rest.starts_with("//")) {
                break;
            }
            self.at += rest.find(['\r', '\n']).unwrap_or(rest.len());
        }
    }
    fn take(&mut self, s: &str) -> bool {
        self.space();
        if self.rest().starts_with(s) {
            self.last_token = self.at;
            self.at += s.len();
            true
        } else {
            false
        }
    }
    fn expect(&mut self, s: &str) -> HtsResult<()> {
        if self.take(s) {
            Ok(())
        } else {
            Err(self.error(false))
        }
    }
    fn word(&mut self) -> &'a str {
        self.space();
        let start = self.at;
        while matches!(
            self.rest().as_bytes().first(),
            Some(b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'_' | b'$')
        ) {
            self.at += 1;
        }
        &self.src[start..self.at]
    }

    fn string(&mut self, quote: char) -> HtsResult<Value<'a>> {
        // The caller has consumed the backslash but not the 'u'. Decode
        // exactly four ASCII hex digits without slicing through a scalar.
        fn escaped_unit(raw: &str) -> Option<u16> {
            let digits = raw.strip_prefix('u')?.get(..4)?;
            if !digits.bytes().all(|b| b.is_ascii_hexdigit()) {
                return None;
            }
            u16::from_str_radix(digits, 16).ok()
        }

        self.at += 1;
        let start = self.at;
        let mut text = None::<JStr>;
        while let Some(c) = self.rest().chars().next() {
            self.at += c.len_utf8();
            if c == quote {
                return Ok(match text {
                    None => Value::Text(Cow::Borrowed(&self.src[start..self.at - 1])),
                    Some(out) => Value::from_utf16(out),
                });
            }
            if c == '\\' {
                let Some(next) = self.rest().chars().next() else {
                    return Err(self.error(true));
                };
                let out = text.get_or_insert_with(|| JStr::from(&self.src[start..self.at - 1]));
                if let Some(unit) = escaped_unit(self.rest()) {
                    self.at += 5;
                    out.push_unit(unit);
                    continue;
                }
                if next != quote && next != '\\' {
                    out.push_unit(b'\\' as u16);
                }
                out.push_str(next.encode_utf8(&mut [0; 4]));
                self.at += next.len_utf8();
            } else if let Some(out) = &mut text {
                out.push_str(c.encode_utf8(&mut [0; 4]));
            }
        }
        Err(self.error(true))
    }
    fn digits(&mut self) {
        while self
            .rest()
            .as_bytes()
            .first()
            .is_some_and(u8::is_ascii_digit)
        {
            self.at += 1;
        }
    }
    fn integer(&mut self, digits: &'a str, radix: u32) -> HtsResult<Value<'a>> {
        let long = self.rest().starts_with(['L', 'l']);
        let big = self.rest().starts_with(['H', 'h']);
        if long || big {
            self.at += 1;
        }
        if !big {
            if let Ok(n) = i64::from_str_radix(digits, radix) {
                return Ok(if long || i32::try_from(n).is_err() {
                    Value::Long(n)
                } else {
                    Value::Integer(n)
                });
            }
            if long {
                let mut message = format!("java.lang.NumberFormatException: For input string: \"{digits}\"");
                if radix != 10 {
                    message.push_str(&format!(" under radix {radix}"));
                }
                return Err(Failure(3, message));
            }
        }
        // A bare integer that overflows Long is a BigInteger, whereas an
        // explicit L suffix above insists on a representable Long.
        BigInt::parse_bytes(digits.as_bytes(), radix)
            .map(|n| Value::Big(Cow::Owned(n)))
            .ok_or_else(|| unsupported("JEXL integer literal"))
    }
    fn number(&mut self) -> HtsResult<Value<'a>> {
        let start = self.at;
        if self.rest().starts_with("0x") || self.rest().starts_with("0X") {
            self.at += 2;
            let digits = self.at;
            while self.rest().as_bytes().first().is_some_and(u8::is_ascii_hexdigit) {
                self.at += 1;
            }
            if digits == self.at {
                return Err(self.error(false));
            }
            return self.integer(&self.src[digits..self.at], 16);
        }
        self.digits();
        // A floating literal requires digits on both sides of the point.
        // Exponents and float/double suffixes can only follow that fraction.
        if self.rest().starts_with('.') {
            if !self.rest().as_bytes().get(1).is_some_and(u8::is_ascii_digit) {
                return Err(self.error(false));
            }
            self.at += 1;
            self.digits();
            if self.rest().starts_with(['e', 'E']) {
                // An incomplete exponent is lexed as the start of the
                // following expression, not as part of the decimal token.
                let exponent = self.at;
                self.at += 1;
                if self.rest().starts_with(['+', '-']) {
                    self.at += 1;
                }
                let first_digit = self.at;
                self.digits();
                if self.at == first_digit {
                    self.at = exponent;
                }
            }
            let n = &self.src[start..self.at];
            // Unlike Java source, the JEXL2 parser defaults to Float.
            // Parse directly at the requested precision before promotion.
            if self.rest().starts_with(['D', 'd']) {
                self.at += 1;
                return double::parseDouble(&JStr::from(n))
                    .map(Value::Real)
                    .map_err(|_| self.error(false));
            }
            if self.rest().starts_with(['F', 'f']) {
                self.at += 1;
            }
            let raw = ruhtsjdk::htsjdk::samtools::util::FormatUtil::new()
                .parseFloat(n)
                .map_err(|_| self.error(false))?;
            return FloatLiteral::new(raw).map(Value::Single);
        }
        let radix = if self.at > start + 1 && self.src.as_bytes()[start] == b'0' {
            if let Some(i) = self.src[start..self.at].find(['8', '9']) {
                self.at = start + i;
            }
            8
        } else {
            10
        };
        self.integer(&self.src[start..self.at], radix)
    }

    fn unary(&mut self, op: &'a str, depth: usize) -> HtsResult<Node<'a>> {
        let operator_end = self.at;
        self.space();
        // Bitwise errors point at the entire node. Unary minus reports
        // the offending operand alone.
        let start = if op == "~" { operator_end - op.len() } else { self.at };
        let arg = self.parse(Self::UNARY_PRECEDENCE, depth + 1)?;
        let end = self.src[..self.at].trim_end().len();
        // An unsuffixed integer literal requests an Integer. Its positive
        // magnitude may need a Long even though the negated value fits.
        // Parenthesized expressions and explicit Longs keep their type.
        if let Node::Literal(Value::Long(n)) = &arg {
            let token = &self.src[start..end];
            if op == "-" && token.as_bytes().first().is_some_and(u8::is_ascii_digit)
                && !token.ends_with(['l', 'L'])
            {
                if let Ok(signed) = i32::try_from(-*n) {
                    return Ok(Node::Literal(Value::Integer(i64::from(signed))));
                }
            }
        }
        Ok(Node::Unary(op, Box::new(arg), SourceSpan { start, end }))
    }

    fn operand(&mut self, depth: usize) -> HtsResult<Node<'a>> {
        let start = self.at;
        self.last_token = start;
        let Some(c) = self.rest().chars().next() else {
            return Err(self.error(false));
        };
        match c {
            '(' => {
                self.at += 1;
                let a = self.parse(0, depth + 1)?;
                self.expect(")")?;
                Ok(a)
            }
            '[' => {
                self.at += 1;
                let mut elements = Vec::new();
                if !self.take("]") {
                    loop {
                        self.space();
                        if self.rest().starts_with([',', ']']) {
                            // Parenthesis lookahead fails at the opening
                            // parenthesis for an invalid literal element.
                            if let Some(prefix) = self.src[..start].trim_end().strip_suffix('(') {
                                self.at = prefix.len();
                            }
                            return Err(self.error(false));
                        }
                        elements.push(self.parse(0, depth + 1)?);
                        if !self.take(",") {
                            break;
                        }
                    }
                    self.expect("]")?;
                }
                Ok(Node::Array(elements))
            }
            '!' | '-' | '~' => {
                self.at += 1;
                self.unary(&self.src[start..self.at], depth)
            }
            '"' | '\'' => Ok(Node::Literal(self.string(c)?)),
            '0'..='9' => Ok(Node::Literal(self.number()?)),
            _ => match self.word() {
                "true" => Ok(Node::Literal(Value::Bool(true))),
                "false" => Ok(Node::Literal(Value::Bool(false))),
                "null" => Ok(Node::Literal(Value::Null)),
                "size" => {
                    self.expect("(")?;
                    let arg = self.parse(0, depth + 1)?;
                    self.expect(")")?;
                    Ok(Node::Size(Box::new(arg), SourceSpan { start, end: self.at }))
                }
                name @ ("not" | "empty") => {
                    if name == "empty" {
                        self.space();
                        let invalid = matches!(self.rest().as_bytes().first(), Some(b'!' | b'-' | b'0'..=b'9'))
                            || matches!(Self::new(self.src, self.at).word(),
                                "null" | "true" | "false" | "empty" | "size");
                        if invalid {
                            return Err(self.error(false));
                        }
                    }
                    let op = if name == "not" { "!" } else { name };
                    self.unary(op, depth)
                }
                "" if matches!(c, ')' | '.' | '<' | '>' | ']' | ',' | '+' | ':' | '&' | '|' | '^') => Err(self.error(false)),
                "" if c.is_whitespace() => Err(self.error(true)),
                "" => Err(unsupported("JEXL scalar operand")),
                name => Ok(Node::Tag(TagRef::new(name, start))),
            },
        }
    }
    fn operator(&mut self) -> Option<(&'static str, u8)> {
        for (token, op, level) in [
            ("==", "==", 8),
            ("!=", "!=", 8),
            ("=~", "=~", 8),
            ("!~", "!~", 8),
            ("<=", "<=", 9),
            (">=", ">=", 9),
            ("<", "<", 9),
            (">", ">", 9),
            ("&&", "&&", 4),
            ("||", "||", 3),
            ("and", "&&", 4),
            ("or", "||", 3),
            ("|", "|", 5),
            ("^", "^", 6),
            ("&", "&", 7),
            ("eq", "==", 8),
            ("ne", "!=", 8),
            ("lt", "<", 9),
            ("gt", ">", 9),
            ("ge", ">=", 9),
            ("le", "<=", 9),
            ("+", "+", 10),
            ("-", "-", 10),
            ("*", "*", 11),
            ("/", "/", 11),
            ("%", "%", 11),
            ("div", "/", 11),
            ("mod", "%", 11),
            ("=", "=", 1),
            ("?:", "?:", 2),
            ("?", "?", 2),
            (".", ".", 13),
        ] {
            if let Some(tail) = self.rest().strip_prefix(token) {
                if token.as_bytes()[0].is_ascii_alphabetic()
                    && tail.starts_with(|c: char| c.is_alphanumeric() || c == '_')
                {
                    continue;
                }
                self.at += token.len();
                return Some((op, level));
            }
        }
        None
    }

    fn parse(&mut self, min: u8, depth: usize) -> HtsResult<Node<'a>> {
        // Guard recursive descent and evaluation of command-line expressions.
        if depth > 128 || self.nodes > 1024 {
            return Err(unsupported("deeply nested JEXL expression"));
        }
        self.nodes += 1;
        self.space();
        let start = self.at;
        let mut lhs = self.operand(depth)?;
        // In JEXL2 an array access starts with an identifier or a
        // parenthesized expression. A bare literal followed by [..] starts
        // a second expression and triggers the normal ambiguity diagnostic.
        if matches!(lhs, Node::Tag(..)) || self.src[start..].starts_with('(') {
            let mut keys = Vec::new();
            while self.take("[") {
                self.space();
                let start = self.at;
                let expr = self.parse(0, depth + 1)?;
                let end = self.src[..self.at].trim_end().len();
                let kind = if !matches!(expr, Node::Literal(_)) || !self.src.as_bytes()[start].is_ascii_digit() {
                    IndexKind::Computed
                } else if matches!(expr, Node::Literal(Value::Single(_) | Value::Real(_)))
                    || self.src[start..end].ends_with(['l', 'L', 'h', 'H'])
                {
                    IndexKind::OtherNumber
                } else {
                    IndexKind::IntLiteral
                };
                keys.push(IndexKey { expr, span: SourceSpan { start, end }, kind });
                self.expect("]")?;
            }
            if !keys.is_empty() {
                lhs = Node::Index(Box::new(lhs), keys);
            }
        }
        let mut additive = None;
        loop {
            let at = self.at;
            self.space();
            let op_start = self.at;
            let Some((op, level)) = self.operator() else {
                break;
            };
            if level < min {
                self.at = at;
                break;
            }
            self.nodes += 1;
            if self.nodes > 1024 {
                return Err(unsupported("long JEXL expression"));
            }
            if op == "." {
                // Only quoted text and references can start a method
                // chain directly. Other scalar literals need parentheses.
                if matches!(lhs, Node::Literal(_)) && !self.src[start..].starts_with(['(', '\'', '"']) {
                    self.at = op_start;
                    return Err(self.error(false));
                }
                let method = self.word();
                let start = self.at - method.len();
                // A dotted decimal property is an integer subscript in JEXL.
                // Reuse the bounded array accessor, never object introspection.
                if self.record && !method.is_empty() && method.bytes().all(|b| b.is_ascii_digit()) {
                    let index = method.parse::<i32>().map_err(|_| self.error(false))?;
                    let property = IndexKey {
                        expr: Node::Literal(Value::Integer(i64::from(index))),
                        span: SourceSpan { start, end: self.at },
                        kind: IndexKind::IntLiteral,
                    };
                    lhs = Node::Index(Box::new(lhs), vec![property]);
                    continue;
                }
                self.expect("(")?;
                let mut last = None;
                let arg = if self.take(")") {
                    None
                } else {
                    let expr = self.parse(0, depth + 1)?;
                    if matches!(method, "substring" | "indexOf" | "lastIndexOf" | "startsWith")
                        && self.take(",")
                    {
                        last = Some(Box::new(self.parse(0, depth + 1)?));
                    }
                    self.expect(")")?;
                    Some(Box::new(expr))
                };
                if self.record {
                    if let Node::Tag(tag) = &lhs {
                        if matches!(tag.name, "vc" | "g") {
                            if arg.is_some() {
                                return Err(Failure(69, "JEXL accessor arguments unsupported".into()));
                            }
                            lhs = Node::Accessor(RecordAccessor::resolve(tag.name, method)?);
                            continue;
                        }
                    }
                    // The record profile allows only these existing scalar methods.
                    let permitted = match (arg.is_some(), last.is_some()) {
                        (false, false) => matches!(method,
                            "length" | "isEmpty" | "isBlank" | "trim" | "toString" | "size"
                            | "booleanValue" | "byteValue" | "shortValue" | "intValue"
                            | "longValue" | "floatValue" | "doubleValue" | "isInfinite" | "isNaN"),
                        (true, false) => matches!(method,
                            "matches" | "equalsIgnoreCase" | "equals" | "contentEquals"
                            | "contains" | "startsWith" | "endsWith" | "substring"
                            | "indexOf" | "lastIndexOf"),
                        (true, true) => matches!(method,
                            "substring" | "indexOf" | "lastIndexOf" | "startsWith"),
                        _ => false,
                    };
                    if !permitted {
                        return Err(Failure(69, format!("Unsupported JEXL scalar method {method}")));
                    }
                }
                let span = SourceSpan { start, end: self.at };
                lhs = match (method, arg) {
                    ("matches", arg) => {
                        Node::regex(
                            lhs,
                            *arg.ok_or_else(|| self.error(false))?,
                            RegexCall::Method(span),
                        )
                    }
                    ("equalsIgnoreCase", Some(arg)) => match *arg {
                        Node::Literal(Value::Text(text)) => {
                            Node::IgnoreCaseLiteral(Box::new(lhs), text, OnceLock::new(), span)
                        }
                        other => Node::Method(Box::new(lhs), method, Some(Box::new(other)), None, span),
                    },
                    (_, arg) => Node::Method(Box::new(lhs), method, arg, last, span),
                };
            } else if matches!(op, "?" | "?:") {
                let yes = if op == "?" {
                    let branch = self.parse(0, depth + 1)?;
                    self.expect(":")?;
                    Some(Box::new(branch))
                } else {
                    None
                };
                let no = self.parse(level, depth + 1)?;
                lhs = Node::Conditional(Box::new(lhs), yes, Box::new(no));
            } else {
                let token = SourceSpan { start: op_start, end: self.at };
                // JEXL2 stores an unparenthesized chain of sums and
                // differences in one AST node. Its second child remains
                // the first operator even if a later operand is null.
                let operator = if matches!(op, "+" | "-") {
                    *additive.get_or_insert(token)
                } else {
                    token
                };
                let mut rhs = self.parse(level + 1, depth + 1)?;
                let end = self.src[..self.at].trim_end_matches([' ', '\t', '\r', '\n']).len();
                let span = SourceSpan { start, end };
                lhs = if matches!(op, "=~" | "!~") {
                    Node::regex(lhs, rhs, RegexCall::Operator { invert: op == "!~", span })
                } else {
                    if matches!(op, "==" | "!=" | "<" | "<=" | ">" | ">=" |
                        "+" | "-" | "*" | "/" | "%" | "&" | "|" | "^")
                    {
                        lhs.integer_tag(&rhs);
                        rhs.integer_tag(&lhs);
                    }
                    Node::Binary(op, Box::new(lhs), Box::new(rhs), span, operator)
                };
            }
        }
        Ok(lhs)
    }
}
