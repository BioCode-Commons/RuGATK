//! GATK's public description syntax for insert-size distributions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    insert_size_distribution_shape::{badInput, InsertSizeDistributionShape, IntegerDistribution},
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr, math},
    util::regex::pattern::Pattern,
};
use std::{fmt, sync::OnceLock};

const DESCRIPTION_PATTERN: &str =
    r"^\s*(?<name>[^\s\(\)]+)\s*\((?<mean>[^,\(\)]+?)\s*(?:,\s*(?<stddev>[^,\(\)]+?)\s*)?\)\s*";

pub struct InsertSizeDistribution {
    description: String,
}

impl InsertSizeDistribution {
    pub fn new(description: &str) -> HtsResult<Self> {
        let result = Self { description: description.into() };
        result.initializeDistribution()?;
        Ok(result)
    }

    fn dist(&self) -> HtsResult<IntegerDistribution> {
        // The Java accessors initialize on every call. A changed or
        // removed metadata file must not be masked by a cached value.
        self.initializeDistribution()
    }

    fn initializeDistribution(&self) -> HtsResult<IntegerDistribution> {
        let description = self.description.as_str();
        static PATTERN: OnceLock<Result<Pattern, String>> = OnceLock::new();
        let pattern = PATTERN.get_or_init(|| Pattern::compile(DESCRIPTION_PATTERN)
            .map_err(|e| format!("{e:?}")))
            .as_ref().map_err(|message| Failure(69, message.clone()))?;
        let captures = pattern.matches(description)
            .map_err(|e| Failure(69, format!("{e:?}")))?
            .ok_or_else(|| badInput(format!(
                "unsupported insert size distribution description format: {description}"
            )))?;
        let item = |i: usize| captures.get(i).and_then(Option::as_ref).map(JStr::to_string_lossy);
        let missing = || badInput(format!("the insert-size distribution spec is not up to standard: {description}"));
        let name = item(1).ok_or_else(missing)?;
        let mean = item(2).ok_or_else(missing)?;
        let shape = self.extractDistributionShape(&name)?;
        if let Some(stddev) = item(3) {
            let mean = self.extractDoubleParameter("mean", &mean, 0., f64::MAX)?;
            let stddev = self.extractDoubleParameter("stddev", &stddev, 0., f64::MAX)?;
            shape.fromMeanAndStdDeviation(mean, stddev)
        } else {
            shape.fromReadMetadataFile(&mean)
        }
    }

    fn extractDistributionShape(&self, name: &str) -> HtsResult<InsertSizeDistributionShape> {
        InsertSizeDistributionShape::decode(name).ok_or_else(|| badInput(format!(
            "unsupported insert size distribution name '{name}' in description: {}", self.description
        )))
    }

    fn extractDoubleParameter(&self, name: &str, text: &str, min: f64, max: f64) -> HtsResult<f64> {
        let value = double::parseDouble(&JStr::from(text)).map_err(|_| badInput(format!(
            "bad {name} string '{text}' in insert size distribution description: {}", self.description
        )))?;
        if !value.is_finite() || value < min || value > max {
            return Err(badInput(format!(
                "bad {name} value '{}' in insert size distribution description: {}",
                double::toString(value), self.description
            )));
        }
        Ok(value)
    }

    pub fn mean(&self) -> HtsResult<f64> { Ok(self.dist()?.getNumericalMean()) }
    pub fn variance(&self) -> HtsResult<f64> { Ok(self.dist()?.getNumericalVariance()) }
    pub fn stddev(&self) -> HtsResult<f64> { Ok(math::sqrt(self.variance()?)) }
    pub fn minimum(&self) -> HtsResult<i32> { Ok(self.dist()?.getSupportLowerBound().max(0)) }
    pub fn maximum(&self) -> HtsResult<i32> { Ok(self.dist()?.getSupportUpperBound()) }
    pub fn probability(&self, size: i32) -> HtsResult<f64> { self.dist()?.probability(size) }
    pub fn logProbability(&self, size: i32) -> HtsResult<f64> { self.dist()?.logProbability(size) }
}

impl fmt::Display for InsertSizeDistribution {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.description)
    }
}
