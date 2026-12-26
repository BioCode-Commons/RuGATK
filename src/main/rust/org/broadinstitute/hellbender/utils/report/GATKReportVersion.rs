#![allow(non_snake_case, non_camel_case_types)]
use crate::{failure::HtsResult, variant_walker::native::user};
#[derive(Clone, Copy)]
pub(crate) enum GATKReportVersion {
    V0_1,
    V0_2,
    V1_0,
    V1_1,
}
impl GATKReportVersion {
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
        Err(user(format!(
            "Bad input: The GATK report has an unknown/unsupported version in the header: {header}"
        )))
    }
}
