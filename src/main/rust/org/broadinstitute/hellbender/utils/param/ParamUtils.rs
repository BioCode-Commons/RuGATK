//! ParamUtils.java. Primitive overloads with identical bodies are monomorphized
//! as inRange::<i32>, inRange::<i64> and inRange::<f64>, and likewise for the
//! two positive checks. The module is not instantiable (private constructor).
#![allow(non_snake_case)]

use crate::failure::{DetailedFailure, Failure, HtsResult};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr},
    util::formatter::DoubleFormat,
};
use std::{
    cmp::Ordering,
    fmt::Display,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

/// Java divides by the rounded result of Math.log(2.0).
pub const INV_LOG_2: f64 = 1.0 / std::f64::consts::LN_2;

fn illegal(message: impl Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn validateArg(condition: bool, message: impl Display) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(illegal(message))
    }
}

pub fn inRange<T: PartialOrd>(val: T, min: T, max: T, message: impl Display) -> HtsResult<T> {
    // Both comparisons must succeed. This rejects NaN and returns the original signed zero.
    validateArg(val >= min && val <= max, message)?;
    Ok(val)
}

/// inRange(long, double, double, String): compare a promoted copy and return
/// the unrounded long, including values outside the exact range of double.
pub fn inRangeLongDouble(val: i64, min: f64, max: f64, message: impl Display) -> HtsResult<i64> {
    let promoted = val as f64;
    validateArg(promoted >= min && promoted <= max, message)?;
    Ok(val)
}

pub fn isPositiveOrZero<T: PartialOrd + Default>(val: T, message: impl Display) -> HtsResult<T> {
    validateArg(val >= T::default(), message)?;
    Ok(val)
}

pub fn isNegativeOrZero(val: f64, message: impl Display) -> HtsResult<f64> {
    validateArg(val <= 0.0, message)?;
    Ok(val)
}

pub fn isPositive<T: PartialOrd + Default>(val: T, message: impl Display) -> HtsResult<T> {
    validateArg(val > T::default(), message)?;
    Ok(val)
}

pub fn isFinite(val: f64, message: impl Display) -> HtsResult<f64> {
    validateArg(val.is_finite(), message)?;
    Ok(val)
}

#[inline]
fn log(value: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        // HotSpot on x86-64 returns the negative quiet NaN for log(x < 0).
        // Leave -0.0 and NaN inputs to the shared JDK implementation.
        if value < 0.0 {
            return f64::from_bits(0xfff8_0000_0000_0000);
        }
        rupicard_jdk::java::lang::math::log_with_reciprocal(
            value,
            crate::math_utils_native::reciprocalEstimate,
        )
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        value.ln()
    }
}

pub fn logb(val: f64, base: f64) -> f64 {
    log(val) / log(base)
}

pub fn log2(val: f64) -> f64 {
    log(val) * INV_LOG_2
}

fn io_failure(error: io::Error) -> Failure {
    // The upstream reader uses the same "write" message as the two writers.
    DetailedFailure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: Cannot write to file.".into(),
        Some(error.to_string()),
    )
}

fn write_file(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>,
) -> HtsResult<()> {
    let mut stream = BufWriter::new(File::create(path).map_err(io_failure)?);
    write(&mut stream)
        .and_then(|()| stream.flush())
        .map_err(io_failure)
}

/// Null strings in a non-null iterable participate in Java string concatenation.
pub fn writeStringListToFile<'a>(
    stringIterator: Option<impl IntoIterator<Item = Option<&'a str>>>,
    outputFile: &Path,
) -> HtsResult<()> {
    let strings = stringIterator.ok_or_else(|| illegal("String list cannot be null"))?;
    write_file(outputFile, |writer| {
        for s in strings {
            writeln!(writer, "{}", s.unwrap_or("null"))?;
        }
        Ok(())
    })
}

pub fn writeValuesToFile(data: Option<&[f64]>, outputFile: &Path) -> HtsResult<()> {
    let data = data.ok_or_else(|| illegal("input data cannot be null"))?;
    let separator = if cfg!(windows) { "\r\n" } else { "\n" };
    write_file(outputFile, |writer| {
        for &value in data {
            write!(writer, "{}{separator}", double::toString(value))?;
        }
        Ok(())
    })
}

pub fn readValuesFromFile(inputFile: Option<&Path>) -> HtsResult<Vec<f64>> {
    let path = inputFile.ok_or_else(|| illegal("input file cannot be null"))?;
    let mut reader = BufReader::new(File::open(path).map_err(io_failure)?);
    let mut result = Vec::new();
    let mut bytes = Vec::new();
    loop {
        bytes.clear();
        let count = reader
            .read_until(b'\n', &mut bytes)
            .map_err(|e| Failure(3, format!("java.io.UncheckedIOException: {e}")))?;
        if count == 0 {
            break;
        }
        // BufferedReader recognizes CR, LF and CRLF, even in the same file.
        if bytes.last() == Some(&b'\n') {
            bytes.pop();
        }
        if bytes.last() == Some(&b'\r') {
            bytes.pop();
        }
        for field in bytes.split(|&c| c == b'\r') {
            let s = String::from_utf8_lossy(field);
            result.push(
                double::parseDouble(&JStr::from(s.as_ref()))
                    .map_err(|e| Failure(3, e.to_string()))?,
            );
        }
    }
    Ok(result)
}

// Commons Lang Range.between orders its endpoints using boxed Double.compareTo.
// Java orders all NaNs together after +infinity and distinguishes the two zeros.
fn double_order(left: f64, right: f64) -> Ordering {
    match (left.is_nan(), right.is_nan()) {
        (false, false) => left.total_cmp(&right),
        (a, b) => a.cmp(&b),
    }
}

/// inRange(Range<Double>, double, String), using a natural-order closed range.
pub fn inRangeDoubleRange(
    validRange: Option<(f64, f64)>,
    value: f64,
    definition: Option<&str>,
) -> HtsResult<f64> {
    let (mut min, mut max) =
        validRange.ok_or_else(|| illegal("Null object is not allowed here."))?;
    if double_order(min, max).is_gt() {
        std::mem::swap(&mut min, &mut max);
    }
    if double_order(value, min).is_lt() || double_order(value, max).is_gt() {
        let report = |e: rupicard_jdk::java::util::formatter::FormatError| {
            Failure(3, format!("{}: {}", e.class, e.message))
        };
        let g = DoubleFormat::parse("%g").map_err(report)?;
        let formatted = |x| g.format(x).map_err(report);
        return Err(illegal(format_args!(
            "invalid value for {}: {} is not in [{}, {}]",
            definition.unwrap_or("null"),
            formatted(value)?,
            formatted(min)?,
            formatted(max)?
        )));
    }
    Ok(value)
}

/// inRange(Range<Integer>, int, String). Null definitions omit the label.
pub fn inRangeIntRange(
    validRange: Option<(i32, i32)>,
    value: i32,
    definition: Option<&str>,
) -> HtsResult<i32> {
    let (a, b) = validRange.ok_or_else(|| illegal("Null object is not allowed here."))?;
    let (min, max) = (a.min(b), a.max(b));
    if !(min..=max).contains(&value) {
        let prefix = definition.map_or_else(
            || "invalid value".to_owned(),
            |s| format!("invalid value for {s}"),
        );
        return Err(illegal(format_args!(
            "{prefix}: {value} is not in [{min}, {max}]"
        )));
    }
    Ok(value)
}

pub fn isValidArrayOffsetAndRangeLength(
    from: i32,
    length: i32,
    arrayLength: i32,
    definition: Option<&str>,
) -> HtsResult<()> {
    let reason = if length < 0 {
        "range length cannot be negative"
    } else if from < 0 {
        "range offset cannot be negative"
    } else if from.wrapping_add(length) > arrayLength {
        "range goes beyond the end of the array"
    } else {
        return Ok(());
    };
    Err(illegal(format_args!(
        "{reason} for {}",
        definition.unwrap_or("null")
    )))
}
