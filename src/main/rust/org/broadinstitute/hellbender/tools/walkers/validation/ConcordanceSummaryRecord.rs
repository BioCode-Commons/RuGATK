//! GATK 4.7.0.0 ConcordanceSummaryRecord and its tabular writer.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use crate::variant_walker::native::user;
use rupicard_jdk::java::lang::{double, math};
use std::{fs::File, io::Write};

pub struct ConcordanceSummaryRecord {
    pub variant_type: &'static str,
    pub true_positives: i64,
    pub false_positives: i64,
    pub false_negatives: i64,
}

impl ConcordanceSummaryRecord {
    pub fn getSensitivity(&self) -> f64 {
        self.true_positives as f64 / self.true_positives.wrapping_add(self.false_negatives) as f64
    }
    pub fn getPrecision(&self) -> f64 {
        self.true_positives as f64 / self.true_positives.wrapping_add(self.false_positives) as f64
    }

    fn composeLine(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            self.variant_type,
            self.true_positives,
            self.false_positives,
            self.false_negatives,
            rounded(self.getSensitivity()),
            rounded(self.getPrecision())
        )
    }
}

// DataLine.set(value, 3) calls MathUtils.roundToNDecimalPlaces then
// Double.toString. For nonnegative rates nextUp(x)-x is Math.ulp(x).
// A zero denominator produces NaN, rounded to zero by Java Math.round.
fn rounded(rate: f64) -> String {
    let ulp = rate.next_up() - rate;
    let rounded = math::round_f64((rate + ulp) * 1000.0) as f64 / 1000.0;
    double::toString(rounded)
}

pub(crate) fn write(path: &str, records: &[ConcordanceSummaryRecord]) -> HtsResult<()> {
    let mut out = File::create(path).map_err(|_| {
        user(format!(
            "Encountered an IO exception while reading from {path}."
        ))
    })?;
    let mut text = String::from("type\tTP\tFP\tFN\tRECALL\tPRECISION\n");
    for record in records {
        text.push_str(&record.composeLine());
    }
    out.write_all(text.as_bytes())
        .map_err(|_| user("Encountered an IO exception writing the concordance summary table"))
}
