//! Ordered flow quality bins. Keys retain the original double precision;
//! two distinct bins may legitimately render with the same six digits.
#![allow(non_snake_case)]
use crate::{compare_matrix::fixedDigits, failure::HtsResult, queryname_sam::exception};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufWriter, Write},
};

#[derive(Default)]
pub(crate) struct SeriesStats {
    bins: BTreeMap<u64, i32>,
    count: i32,
    intCount: i32,
    sum: f64,
}
impl SeriesStats {
    // Flow qualities and summed probabilities are finite and nonnegative.
    // For this domain the unsigned bit pattern has the Java Double order.
    pub(crate) fn add(&mut self, v: f64) {
        *self.bins.entry(v.to_bits()).or_default() += 1;
        self.count += 1;
        self.sum += v;
    }
    pub(crate) fn addInt(&mut self, v: u8) {
        self.add(v as f64);
        self.intCount += 1;
    }
    fn isIntKeys(&self) -> bool {
        self.count == self.intCount
    }
    pub(crate) fn getCount(&self) -> i32 {
        self.count
    }
    pub(crate) fn getMin(&self) -> f64 {
        self.bins
            .keys()
            .next()
            .copied()
            .map(f64::from_bits)
            .unwrap_or(f64::NAN)
    }
    pub(crate) fn getMax(&self) -> f64 {
        self.bins
            .keys()
            .next_back()
            .copied()
            .map(f64::from_bits)
            .unwrap_or(f64::NAN)
    }
    pub(crate) fn getMean(&self) -> f64 {
        self.sum / self.count as f64
    }
    pub(crate) fn getMedian(&self) -> f64 {
        self.getPercentile(50.0)
    }
    pub(crate) fn getStd(&self) -> f64 {
        let mean = self.getMean();
        let mut vsum = 0.0;
        for (&value, &n) in &self.bins {
            let delta = f64::from_bits(value) - mean;
            vsum += (delta * delta) * n as f64;
        }
        (vsum / self.count as f64).sqrt()
    }
    pub(crate) fn getPercentile(&self, p: f64) -> f64 {
        let threshold = (self.count as f64 * p / 100.0) as i32;
        let mut index = 0;
        for (&bits, &n) in &self.bins {
            index += n;
            if threshold < index {
                return f64::from_bits(bits);
            }
        }
        self.bins
            .keys()
            .next_back()
            .copied()
            .map(f64::from_bits)
            .unwrap_or(f64::NAN)
    }
    fn format(&self, v: f64) -> String {
        if self.isIntKeys() {
            (v as i32).to_string()
        } else {
            fixedDigits(v, 6)
        }
    }
    fn toDigest(&self) -> String {
        let min = self
            .bins
            .keys()
            .next()
            .copied()
            .map(f64::from_bits)
            .unwrap_or(f64::NAN);
        let max = self
            .bins
            .keys()
            .next_back()
            .copied()
            .map(f64::from_bits)
            .unwrap_or(f64::NAN);
        format!(
            "count={}, min={}, max={}, median={}, bin.count={}",
            self.count,
            self.format(min),
            self.format(max),
            self.format(self.getPercentile(50.0)),
            self.bins.len()
        )
    }
    pub(crate) fn csvWrite(&self, path: &str, verbose: bool) -> HtsResult<()> {
        if verbose {
            eprintln!("Writing SeriesStats {} into {path}", self.toDigest());
        }
        let write = || -> io::Result<()> {
            let mut out = BufWriter::new(File::create(path)?);
            writeln!(out, "value,count")?;
            for (&bits, &n) in &self.bins {
                writeln!(out, "{},{n}", self.format(f64::from_bits(bits)))?;
            }
            out.flush()
        };
        write().map_err(|e| exception("org.broadinstitute.hellbender.exceptions.GATKException", e))
    }
}
