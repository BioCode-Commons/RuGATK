#![allow(non_snake_case, non_camel_case_types)]
use crate::{failure::HtsResult, user_exception::UserException};

#[derive(Clone, Copy, Eq, PartialEq)]
pub(crate) enum GATKReportVersion {
    V0_1,
    V0_2,
    V1_0,
    V1_1,
}

impl GATKReportVersion {
    pub(crate) fn toString(self) -> &'static str {
        match self {
            Self::V0_1 => "v0.1",
            Self::V0_2 => "v0.2",
            Self::V1_0 => "v1.0",
            Self::V1_1 => "v1.1",
        }
    }

    pub(crate) fn equals(self, that: Self) -> bool {
        self == that
    }

    pub(crate) fn fromHeaderNullable(header: Option<&str>) -> HtsResult<Self> {
        Self::fromHeader(header.ok_or_else(|| {
            UserException::BadInput("The GATK report has no version specified in the header")
        })?)
    }

    pub(crate) fn fromHeader(header: &str) -> HtsResult<Self> {
        for (prefix, version) in [
            ("##:GATKReport.v0.1 ", Self::V0_1),
            ("##:GATKReport.v0.2 ", Self::V0_2),
            ("#:GATKReport.v1.0", Self::V1_0),
            ("#:GATKReport.v1.1", Self::V1_1),
        ] {
            if header.starts_with(prefix) {
                return Ok(version);
            }
        }
        Err(UserException::BadInput(format_args!(
            "The GATK report has an unknown/unsupported version in the header: {header}"
        )))
    }
}
