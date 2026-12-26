//! Declaration order is also the ordering of Java's EnumSet.
#![allow(non_camel_case_types)]
use crate::failure::{Failure, HtsResult};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum MetricAccumulationLevel {
    ALL_READS,
    SAMPLE,
    LIBRARY,
    READ_GROUP,
}

impl MetricAccumulationLevel {
    pub(crate) const VALUES: [Self; 4] = [
        Self::ALL_READS,
        Self::SAMPLE,
        Self::LIBRARY,
        Self::READ_GROUP,
    ];
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::ALL_READS => "ALL_READS",
            Self::SAMPLE => "SAMPLE",
            Self::LIBRARY => "LIBRARY",
            Self::READ_GROUP => "READ_GROUP",
        }
    }
    pub(crate) fn parse(raw: &str) -> HtsResult<Self> {
        Self::VALUES.into_iter().find(|level|level.name()==raw).ok_or_else(|| Failure(1,format!(
            "Argument metric-accumulation-level has a bad value: {raw}. '{raw}' is not a valid value for MetricAccumulationLevel. Allowed values are Possible values: {{ALL_READS, SAMPLE, LIBRARY, READ_GROUP}} "
        )))
    }
}
