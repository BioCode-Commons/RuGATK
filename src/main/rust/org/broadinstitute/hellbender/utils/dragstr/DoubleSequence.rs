//! DRAGstr start:step:limit arguments. Retain the descriptor for the command line.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    qual_quantizer::log10,
};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) struct DoubleSequence(Vec<f64>);
fn number(s: &str) -> Option<f64> {
    // Java DOUBLE_PATTERN accepts a leading dot but no trailing dot, special values or suffix.
    let mut sections = s.split(['e', 'E']);
    let mantissa = sections.next()?;
    let unsigned = mantissa.strip_prefix(['+', '-']).unwrap_or(mantissa);
    if let Some(exponent) = sections.next() {
        let digits = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
        if digits.is_empty()
            || !digits.bytes().all(|b| b.is_ascii_digit())
            || sections.next().is_some()
        {
            return None;
        }
    }
    let (left, right) = unsigned.split_once('.').unwrap_or(("", unsigned));
    if right.is_empty()
        || !left
            .bytes()
            .chain(right.bytes())
            .all(|b| b.is_ascii_digit())
    {
        return None;
    }
    parseDouble(&JStr::from(s)).ok().filter(|x| x.is_finite())
}
impl DoubleSequence {
    pub(crate) fn new(key: &str, s: &str) -> HtsResult<Self> {
        let bad = || {
            Failure(1,format!("Argument {key} has a bad value: {s}. Failure constructing 'DoubleSequence' from the string '{s}'."))
        };
        let mut values = s.split(':');
        let start = values.next().and_then(number).ok_or_else(bad)?;
        let step = values.next().and_then(number).ok_or_else(bad)?;
        let limit = values.next().and_then(number).ok_or_else(bad)?;
        if values.next().is_some() {
            return Err(bad());
        }
        // MathUtils.doubles, including the original tolerance at the final position.
        let tolerance = probability_pow10((log10(step.abs()) - 3.0).min(0.0).floor());
        let diff = limit - start;
        if diff.abs() < tolerance {
            return Ok(Self(vec![start]));
        }
        if diff * step <= 0.0 {
            return Err(bad());
        }
        let length = (1.0 + tolerance + diff / step).floor();
        if length > i32::MAX as f64 {
            return Err(bad());
        }
        if length > 1_000_000.0 {
            return Err(Failure(
                69,
                "DRAGstr parameter grids exceeding one million entries are unsupported.".into(),
            ));
        }
        let mut result = (0..length as usize)
            .map(|i| start + step * i as f64)
            .collect::<Vec<_>>();
        let last = result.last_mut().ok_or_else(bad)?;
        if (*last - limit).abs() <= tolerance {
            *last = limit;
        }
        Ok(Self(result))
    }
    pub(crate) fn toDoubleArray(&self) -> &[f64] {
        &self.0
    }
    // With exactly two values GATK uses the first for both min and max.
    pub(crate) fn min(&self) -> f64 {
        if self.0.len() > 2 {
            self.0[0].min(self.0[self.0.len() - 1])
        } else {
            self.0[0]
        }
    }
    pub(crate) fn max(&self) -> f64 {
        if self.0.len() > 2 {
            self.0[0].max(self.0[self.0.len() - 1])
        } else {
            self.0[0]
        }
    }
    pub(crate) fn step(&self) -> f64 {
        self.0.get(1).map_or(f64::NAN, |x| *x - self.0[0])
    }
}
