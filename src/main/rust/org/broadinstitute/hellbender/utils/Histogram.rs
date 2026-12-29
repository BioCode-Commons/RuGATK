//! Histogram.java. Bin indices, the midpoint and counts use Java's
//! arithmetic widths. Only the final median is scaled back to data units.
#![allow(non_snake_case)]
use crate::{
    compressed_data_list::CompressedDataList,
    failure::{Failure, HtsResult},
};
use rupicard_jdk::java::{
    lang::{double, math},
    util::formatter::{DoubleFormat, FormatError},
};
use std::fmt::Write;

#[derive(Clone)]
pub struct Histogram {
    binSize: f64,
    precision: i64,
    dataList: CompressedDataList<i32>,
}

impl Default for Histogram {
    fn default() -> Self {
        Self::new()
    }
}

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}

fn formatError(e: FormatError) -> Failure {
    Failure(3, format!("{}: {}", e.class, e.message))
}

impl Histogram {
    const BIN_EPSILON: f64 = 0.01;
    pub fn new() -> Self {
        Self {
            binSize: 0.1,
            precision: 1,
            dataList: Default::default(),
        }
    }

    pub fn withBinSize(binSize: f64) -> Self {
        #[cfg(target_arch = "x86_64")]
        let log =
            math::log10_with_reciprocal(binSize, crate::math_utils_native::reciprocalEstimate);
        #[cfg(not(target_arch = "x86_64"))]
        let log = binSize.log10();
        Self {
            binSize,
            precision: math::round_f64(-log),
            dataList: Default::default(),
        }
    }

    /// Unlike add(Double, int), this overload ignores NaN.
    pub fn add(&mut self, d: f64) -> HtsResult<()> {
        if d.is_nan() {
            return Ok(());
        }
        self.addValue(d, 1)
    }

    pub fn addValue(&mut self, d: f64, count: i32) -> HtsResult<()> {
        if count < 1 {
            return Err(invalid("Cannot add non-positive counts to Histogram."));
        }
        let bin = self.getBinnedValue(d);
        if !Self::isValidBinKey(bin) {
            return Err(invalid(format_args!(
                "Histogram values are suspiciously extreme.  Failed to add {} to the Histogram.",
                double::toString(d)
            )));
        }
        self.dataList.add(bin as i32, count);
        Ok(())
    }

    pub fn addHistogram(&mut self, h: &Self) -> HtsResult<()> {
        // Double.equals distinguishes signed zero and treats all NaNs as equal.
        if self.binSize.to_bits() != h.binSize.to_bits()
            && !(self.binSize.is_nan() && h.binSize.is_nan())
        {
            return Err(invalid(format_args!(
                "Histogram bin sizes are mismatched -- cannot add bin size {} to {}",
                double::toString(self.binSize),
                double::toString(h.binSize)
            )));
        }
        self.dataList.addList(&h.dataList);
        Ok(())
    }

    /// For h.add(h) the bin-size equality check always succeeds, even for
    /// a NaN bin size. The same backing list supplies both operands.
    pub fn addSelf(&mut self) {
        self.dataList.addSelf();
    }

    pub fn get(&self, d: f64) -> HtsResult<Option<i32>> {
        let bin = self.getBinnedValue(d);
        if !Self::isValidBinKey(bin) {
            return Err(invalid(format_args!("Requested value is suspiciously extreme.  Failed to retrieve {} from the Histogram.",double::toString(d))));
        }
        Ok(self.dataList.getValueCounts().get(&(bin as i32)).copied())
    }

    pub fn median(&self) -> Option<f64> {
        let counts = self.dataList.getValueCounts();
        let n = counts.values().copied().fold(0_i32, i32::wrapping_add);
        let middle = n.wrapping_add(1) / 2;
        let mut total = 0_i32;
        let mut first = None;
        for (&key, &count) in counts {
            total = total.wrapping_add(count);
            let key = f64::from(key);
            if total > middle {
                return Some(first.map_or(key, |v: f64| (v + key) / 2.0) * self.binSize);
            }
            if total == middle {
                if n % 2 != 0 {
                    return Some(key * self.binSize);
                }
                first = Some(key);
            }
        }
        None
    }

    #[inline]
    fn getBinnedValue(&self, d: f64) -> i64 {
        // Math.round after floor is a saturating conversion, including NaN -> 0.
        ((d + Self::BIN_EPSILON * self.binSize) / self.binSize).floor() as i64
    }
    #[inline]
    fn isValidBinKey(binnedValue: i64) -> bool {
        i32::try_from(binnedValue).is_ok()
    }

    pub fn isEmpty(&self) -> bool {
        self.dataList.isEmpty()
    }

    pub fn toString(&self) -> HtsResult<String> {
        if self.isEmpty() {
            return Ok("NaN".to_owned());
        }
        let mut out = String::new();
        self.encode(&mut out)?;
        Ok(out)
    }

    pub(crate) fn encode(&self, out: &mut String) -> HtsResult<()> {
        if self.isEmpty() {
            return Ok(());
        }
        let format;
        let formatter = if self.precision == 1 {
            None
        } else {
            if self.precision < 0 {
                return Err(Failure(
                    3,
                    "java.util.UnknownFormatConversionException: Conversion = '.'".into(),
                ));
            }
            format = format!("%.{}f", self.precision);
            Some(DoubleFormat::parse(&format).map_err(formatError)?)
        };
        for (i, (&key, &count)) in self.dataList.getValueCounts().iter().enumerate() {
            if i != 0 {
                out.push(',');
            }
            let value = f64::from(key) * self.binSize;
            match &formatter {
                Some(f) => out.push_str(&f.format(value).map_err(formatError)?),
                None => out.push_str(&crate::annotation_utils_native::formatDecimals::<1>(value)),
            }
            write!(out, ",{count}").expect("writing to String");
        }
        Ok(())
    }
}
