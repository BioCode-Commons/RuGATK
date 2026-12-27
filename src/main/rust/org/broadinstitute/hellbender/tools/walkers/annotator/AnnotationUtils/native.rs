//! Locale.US formatting for numeric INFO annotations.
#![allow(non_snake_case)]

/// String.format("%.2f", value) rounds the decimal digit sequence half up.
/// Do not multiply the binary input by 100 or use ties-to-even formatting.
pub fn formatTwoDecimals(value: f64) -> String {
    formatDecimals::<2>(value)
}

pub fn formatFourDecimals(value: f64) -> String {
    formatDecimals::<4>(value)
}

pub fn formatThreeDecimals(value: f64) -> String {
    formatDecimals::<3>(value)
}

pub(crate) fn formatDecimals<const PRECISION: usize>(value: f64) -> String {
    if value.abs() <= i32::MAX as f64 && value.fract() == 0.0 {
        return format!("{value:.PRECISION$}");
    }
    let text = rupicard_jdk::java::lang::double::toString(value);
    if !value.is_finite() {
        return text;
    }
    let negative = text.starts_with('-');
    let positive = text.trim_start_matches('-');
    let (mantissa, exponent) = match positive.split_once('E') {
        Some((m, e)) => (m, e.parse::<i32>().expect("Double.toString exponent")),
        None => (positive, 0),
    };
    let point = mantissa.find('.').unwrap_or(mantissa.len()) as i32 + exponent;
    let mut digits = mantissa.bytes().filter(|&x| x != b'.');
    let mut out = Vec::with_capacity(point.max(1) as usize + PRECISION + 3);
    let end = point + PRECISION as i32;
    for pos in 0.min(point - 1)..end {
        out.push(if pos < 0 {
            b'0'
        } else {
            digits.next().unwrap_or(b'0')
        });
    }
    if end >= 0 && digits.next().is_some_and(|n| n >= b'5') {
        let mut carry = true;
        for digit in out.iter_mut().rev() {
            if *digit == b'9' {
                *digit = b'0';
            } else {
                *digit += 1;
                carry = false;
                break;
            }
        }
        if carry {
            out.insert(0, b'1');
        }
    }
    out.insert(out.len() - PRECISION, b'.');
    if negative {
        out.insert(0, b'-');
    }
    String::from_utf8(out).expect("decimal digits")
}

/// AnnotationUtils uses Commons Lang splitByWholeSeparatorPreserveAllTokens.
/// Both separators are single ASCII code units. Adjacent and trailing
/// separators retain their empty entries, but an empty input has none.
#[cfg(feature = "jvm-free")]
fn decodeAnyASListWithDelim(raw: &str, delimiter: char) -> Vec<String> {
    let clean = raw.replace(['[', ']'], "");
    if clean.is_empty() { return Vec::new(); }
    clean.split(delimiter).map(str::to_owned).collect()
}

#[cfg(feature = "jvm-free")]
pub(crate) fn decodeAnyASListWithRawDelim(raw: &str) -> Vec<String> {
    decodeAnyASListWithDelim(raw, '|')
}

#[cfg(feature = "jvm-free")]
pub(crate) fn decodeAnyASList(raw: &str) -> Vec<String> {
    decodeAnyASListWithDelim(raw, ',')
}

#[cfg(feature = "jvm-free")]
pub(crate) fn encodeStringList(values: &[String]) -> String {
    values.join(",")
}

#[cfg(feature = "jvm-free")]
pub(crate) fn encodeAnyASListWithRawDelim(values: &[String]) -> String {
    values.join("|").replace(['[', ']'], "")
}

#[cfg(feature = "jvm-free")]
pub fn generateMissingDataWarning(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    g: &ruhtsjdk::htsjdk::variant::variantcontext::Genotype,
    likelihoodsPresent: bool,
) -> String {
    let mut message = format!(
        "Annotation will not be calculated at position {}:{} and possibly subsequent",
        vc.getContig(),
        vc.getStart()
    );
    if !g.isCalled() {
        message.push_str(&format!(
            "; genotype for sample {} is not called",
            g.getSampleName().unwrap_or("null")
        ));
    }
    if !likelihoodsPresent {
        message.push_str("; alleleLikelihoodMap is null");
    }
    message
}
