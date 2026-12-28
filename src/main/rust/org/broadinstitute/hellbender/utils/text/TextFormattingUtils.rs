//! UTF-16 positions and Java 17 string operations from TextFormattingUtils.
//! The static API accepts nullable arguments. Report readers have non-null
//! input and keep their tool-level diagnostic for a truncated row.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::j_str::JStr;

/// The private Java constructor prevents instantiation.
pub enum TextFormattingUtils {}

fn null_argument(name: &str) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {name} is null"),
    )
}

impl TextFormattingUtils {
    pub fn getWordStarts(line: Option<&JStr>) -> HtsResult<Vec<i32>> {
        Ok(getWordStarts(line.ok_or_else(|| null_argument("line"))?))
    }

    pub fn splitFixedWidth(
        line: Option<&JStr>,
        columnStarts: Option<&[i32]>,
    ) -> HtsResult<Vec<JStr>> {
        let line = line.ok_or_else(|| null_argument("line"))?;
        let starts = columnStarts.ok_or_else(|| null_argument("columnStarts"))?;
        fields(line, starts, |s| s)
    }

    pub fn splitWhiteSpace(line: Option<&JStr>) -> HtsResult<Vec<JStr>> {
        let line = line.ok_or_else(|| null_argument("line"))?;
        // String.trim removes units <= U+0020. The default regex \s has
        // only six ASCII members, unlike Character.isWhitespace below.
        let trimmed = line.trim();
        if trimmed.isEmpty() {
            return Ok(vec![trimmed]);
        }
        Ok(trimmed
            .as_units()
            .split(|&c| matches!(c, 9..=13 | 32))
            .filter(|field| !field.is_empty())
            .map(JStr::from_slice)
            .collect())
    }
}

pub(crate) fn getWordStarts(line: &JStr) -> Vec<i32> {
    let whitespace = |v: u16| matches!(v, 9..=13 | 28..=32 | 0x1680 | 0x2000..=0x2006 | 0x2008..=0x200a | 0x2028 | 0x2029 | 0x205f | 0x3000);
    line.as_units()
        .windows(2)
        .enumerate()
        .filter(|(_, w)| whitespace(w[0]) && !whitespace(w[1]))
        .map(|(i, _)| (i + 1) as i32)
        .collect()
}

fn fields<T>(line: &JStr, starts: &[i32], convert: impl Fn(JStr) -> T) -> HtsResult<Vec<T>> {
    if starts.is_empty() {
        return Ok(vec![convert(line.trim())]);
    }
    let mut start = 0;
    starts
        .iter()
        .copied()
        .chain([line.length()])
        .map(|end| {
            let value = line
                .substring_range(start, end)
                .map_err(|e| Failure(3, e.to_string()))?;
            start = end;
            Ok(convert(value.trim()))
        })
        .collect()
}

pub(crate) fn splitFixedWidth(line: &JStr, columnStarts: &[i32]) -> HtsResult<Vec<String>> {
    fields(line, columnStarts, |s| s.to_string_lossy())
        .map_err(|_| Failure(2, "Truncated GATK report row.".into()))
}
