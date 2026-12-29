//! Mutually exclusive coverage and fraction targets from DownsamplingMethod.
#![allow(non_snake_case)]

use crate::{
    downsample_type::DownsampleType,
    failure::{Failure, HtsResult},
};
use rupicard_jdk::java::util::formatter::DoubleFormat;
use std::sync::LazyLock;

#[derive(Clone, Copy, Debug)]
pub struct DownsamplingMethod {
    pub r#type: DownsampleType,
    pub toCoverage: Option<i32>,
    pub toFraction: Option<f64>,
}

impl DownsamplingMethod {
    pub const NONE: Self = Self {
        r#type: DownsampleType::NONE,
        toCoverage: None,
        toFraction: None,
    };
    pub const DEFAULT_DOWNSAMPLING_TYPE: DownsampleType = DownsampleType::BY_SAMPLE;

    pub fn new(
        r#type: Option<DownsampleType>,
        toCoverage: Option<i32>,
        toFraction: Option<f64>,
    ) -> HtsResult<Self> {
        // Explicit NONE drops both targets before either one is validated.
        let method = if r#type == Some(DownsampleType::NONE) {
            Self::NONE
        } else {
            Self {
                r#type: r#type.unwrap_or(Self::DEFAULT_DOWNSAMPLING_TYPE),
                toCoverage,
                toFraction,
            }
        };
        method.validate()?;
        Ok(method)
    }

    fn validate(&self) -> HtsResult<()> {
        let message = match (self.toCoverage, self.toFraction) {
            (None, None) if self.r#type != DownsampleType::NONE => {
                "Must specify either toFraction or toCoverage when downsampling."
            }
            (Some(_), Some(_)) => {
                "Downsampling coverage and fraction are both specified. Please choose only one."
            }
            (Some(n), _) if n <= 0 => "toCoverage must be > 0 when downsampling to coverage",
            // Both Java comparisons are false for NaN. Keep its original bits
            // and preserve the sign of a valid negative zero.
            (_, Some(x)) if x < 0.0 || x > 1.0 => {
                "toFraction must be >= 0.0 and <= 1.0 when downsampling to a fraction of reads"
            }
            _ => return Ok(()),
        };
        Err(Failure(2, message.into()))
    }

    pub fn toString(&self) -> HtsResult<String> {
        self.validate()?;
        if self.r#type == DownsampleType::NONE {
            return Ok("Downsampling Settings: No downsampling".into());
        }
        let target = if let Some(n) = self.toCoverage {
            format!("Target Coverage: {n}")
        } else {
            static FORMAT: LazyLock<DoubleFormat<'static>> =
                LazyLock::new(|| DoubleFormat::parse("%.2f").expect("fixed fraction format"));
            let fraction = FORMAT
                .format(self.toFraction.expect("validated fraction"))
                .map_err(|e| Failure(3, format!("{}: {}", e.class, e.message)))?;
            format!("Target Fraction: {fraction}")
        };
        Ok(format!(
            "Downsampling Settings: Method: {:?}, {target}",
            self.r#type
        ))
    }
}
