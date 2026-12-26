//! Validated DRAGstr matrix values. Rows index repeat periods and columns
//! index the number of complete units, both one-based in the public API.
#![allow(non_snake_case)]
#[cfg(feature = "gkl-bgzf")]
use crate::failure::{Failure, HtsResult};
#[cfg(not(feature = "gkl-bgzf"))]
use crate::reference_types::{Failure, HtsResult};
#[cfg(feature = "gkl-bgzf")]
#[path = "DragstrParams/native.rs"]
mod native;
type Matrix = Vec<Vec<f64>>;
pub struct DragstrParams {
    maxPeriod: i32,
    maxRepeats: i32,
    gop: Matrix,
    gcp: Matrix,
    api: Matrix,
    name: String,
}
fn positive(value: i32, msg: &str) -> HtsResult<()> {
    if value <= 0 {
        return Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: {msg}"),
        ));
    }
    Ok(())
}
impl DragstrParams {
    pub fn of(
        maxPeriod: i32,
        maxRepeats: i32,
        gop: Matrix,
        gcp: Matrix,
        api: Matrix,
        name: String,
    ) -> HtsResult<Self> {
        positive(maxPeriod, "max period must be a positive")?;
        positive(maxRepeats, "max repeats must be a positive")?;
        let matrices = [("gop", &gop), ("gcp", &gcp), ("api", &api)];
        for (label, m) in matrices {
            if m.len() != maxPeriod as usize {
                return Err(Failure(3,format!("java.lang.IllegalStateException: input {label} length must match maxPeriod")));
            }
        }
        for i in 0..maxPeriod as usize {
            for j in 0..maxRepeats as usize {
                for (label, m) in matrices {
                    let value=*m[i].get(j).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {j} out of bounds for length {}",m[i].len())))?;
                    if value < 0.0 || !value.is_finite() {
                        return Err(Failure(
                            3,
                            format!("java.lang.IllegalStateException: bad {label} value: {value}"),
                        ));
                    }
                }
            }
        }
        for (label, m) in matrices {
            if m.iter().any(|r| r.len() != maxRepeats as usize) {
                return Err(Failure(2,format!("the {} matrix contains rows with length that does not match the max repeat length",label.to_uppercase())));
            }
        }
        Ok(Self {
            maxPeriod,
            maxRepeats,
            gop,
            gcp,
            api,
            name,
        })
    }
    fn lookup(&self, m: &Matrix, period: i32, repeats: i32) -> HtsResult<f64> {
        positive(period, "period")?;
        positive(repeats, "repeat length in units")?;
        Ok(m[(period.min(self.maxPeriod) - 1) as usize]
            [(repeats.min(self.maxRepeats) - 1) as usize])
    }
    pub fn maximumPeriod(&self) -> i32 {
        self.maxPeriod
    }
    pub fn maximumRepeats(&self) -> i32 {
        self.maxRepeats
    }
    pub fn maximumLengthInBasePairs(&self) -> i32 {
        self.maxPeriod.wrapping_mul(self.maxRepeats)
    }
    pub fn api(&self, period: i32, repeats: i32) -> HtsResult<f64> {
        self.lookup(&self.api, period, repeats)
    }
    pub fn gop(&self, period: i32, repeats: i32) -> HtsResult<f64> {
        self.lookup(&self.gop, period, repeats)
    }
    pub fn gcp(&self, period: i32, repeats: i32) -> HtsResult<f64> {
        self.lookup(&self.gcp, period, repeats)
    }
}
impl std::fmt::Display for DragstrParams {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.name)
    }
}

impl DragstrParams {
    pub(crate) fn setName(&mut self, name: String) {
        self.name = name;
    }
}
