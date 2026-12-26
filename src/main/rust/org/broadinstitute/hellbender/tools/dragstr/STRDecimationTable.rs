//! STR rejection masks indexed by period and number of repeats.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::io::{self, Write};
pub(crate) struct STRDecimationTable(Vec<Vec<i32>>);
impl STRDecimationTable {
    pub(crate) fn new(spec: &str) -> HtsResult<Self> {
        if spec.eq_ignore_ascii_case("NONE") {
            return Ok(Self(vec![vec![0]]));
        }
        if spec.eq_ignore_ascii_case("DEFAULT") {
            // GATK 4.7 STRDecimationTable.DEFAULT_DECIMATION_MATRIX.
            return Ok(Self(vec![
                vec![0],
                vec![0, 10, 10, 9, 8, 7, 5, 3, 1, 0],
                vec![0, 0, 9, 6, 3, 0],
                vec![0, 0, 8, 4, 1, 0],
                vec![0, 0, 6, 0],
                vec![0, 0, 5, 0],
                vec![0, 0, 4, 0],
                vec![0, 0, 1, 0],
                vec![0],
            ]));
        }
        let bad = || {
            Failure(1,format!("Argument decimation has a bad value: {spec}. Failure constructing 'STRDecimationTable' from the string '{spec}'."))
        };
        let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(spec)
            .map_err(|_| bad())?;
        let mut matrix = Vec::new();
        for line in std::str::from_utf8(&bytes).map_err(|_| bad())?.lines() {
            if line.starts_with('#') || line.trim_matches(|c| c <= ' ').is_empty() {
                continue;
            }
            // Java split("\\s+") retains a leading empty field.
            if line.as_bytes()[0].is_ascii_whitespace() {
                return Err(bad());
            }
            let values = line
                .split_ascii_whitespace()
                .map(|v| {
                    parseInt(&JStr::from(v))
                        .ok()
                        .filter(|n| *n >= 0)
                        .ok_or_else(bad)
                })
                .collect::<HtsResult<Vec<_>>>()?;
            matrix.push(values);
        }
        Ok(Self(matrix))
    }
    pub(crate) fn decimationBit(&self, period: usize, repeats: usize) -> i32 {
        self.0
            .get(period)
            .and_then(|row| row.get(repeats))
            .copied()
            .unwrap_or(0)
    }
    pub(crate) fn decimate(&self, mask: i32, period: usize, repeats: usize) -> bool {
        let bits = self.decimationBit(period, repeats);
        mask & 1i32.wrapping_shl(bits as u32).wrapping_sub(1) != 0
    }
    pub(crate) fn print(&self, mut out: impl Write) -> io::Result<()> {
        for row in &self.0 {
            for (i, n) in row.iter().enumerate() {
                if i != 0 {
                    write!(out, "\t")?;
                }
                write!(out, "{n}")?;
            }
            writeln!(out)?;
        }
        out.flush()
    }
}
