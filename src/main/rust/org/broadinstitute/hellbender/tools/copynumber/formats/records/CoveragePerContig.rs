#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::{Failure, HtsResult},
};
use std::collections::HashMap;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CoveragePerContig {
    sampleName: String,
    coveragePerContig: HashMap<String, i32>,
}

impl CoveragePerContig {
    pub fn new(sampleName: &str, coveragePerContig: HashMap<String, i32>) -> HtsResult<Self> {
        if sampleName.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty",
            ));
        }
        Ok(Self {
            sampleName: sampleName.to_owned(),
            coveragePerContig,
        })
    }

    pub fn getSampleName(&self) -> &str {
        &self.sampleName
    }
    pub fn getCoverage(&self, contig: &str) -> HtsResult<i32> {
        self.coveragePerContig.get(contig).copied().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.LinkedHashMap.get(Object)\" is null".into()))
    }

    pub fn hashCode(&self) -> i32 {
        let hash = |name: &str| {
            name.encode_utf16()
                .fold(0_i32, |h, c| h.wrapping_mul(31).wrapping_add(i32::from(c)))
        };
        let entries = self
            .coveragePerContig
            .iter()
            .fold(0_i32, |acc, (key, count)| {
                acc.wrapping_add(hash(key) ^ count)
            });
        hash(&self.sampleName)
            .wrapping_mul(31)
            .wrapping_add(entries)
    }
}
