//! Column offsets are UTF-16 indices as in GATK's TextFormattingUtils.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker::native::user};
use rupicard_jdk::java::lang::j_str::JStr;
pub(crate) fn getWordStarts(line: &JStr) -> Vec<i32> {
    let whitespace = |v: u16| matches!(v,9..=13|28..=32|0x1680|0x2000..=0x2006|0x2008..=0x200a|0x2028|0x2029|0x205f|0x3000);
    line.as_units()
        .windows(2)
        .enumerate()
        .filter(|(_, w)| whitespace(w[0]) && !whitespace(w[1]))
        .map(|(i, _)| (i + 1) as i32)
        .collect()
}
pub(crate) fn splitFixedWidth(line: &JStr, columnStarts: &[i32]) -> HtsResult<Vec<String>> {
    let mut start = 0;
    columnStarts
        .iter()
        .copied()
        .chain([line.length()])
        .map(|end| {
            let value = line
                .substring_range(start, end)
                .map_err(|_| user("Truncated GATK report row."))?;
            start = end;
            Ok(value.trim().to_string_lossy())
        })
        .collect()
}
