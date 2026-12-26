//! An owned variant projection used when the full record is unnecessary.
#![allow(non_snake_case)]

use crate::{gatk_variant::GATKVariant, simple_interval::SimpleInterval};
use ruhtsjdk::htsjdk::samtools::util::Locatable;
use std::fmt;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MinimalVariant {
    interval: Option<SimpleInterval>,
    snp: bool,
    indel: bool,
}

impl MinimalVariant {
    pub fn new(interval: impl Into<Option<SimpleInterval>>, isSNP: bool, isIndel: bool) -> Self {
        Self {
            interval: interval.into(),
            snp: isSNP,
            indel: isIndel,
        }
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }

    pub fn hashCode(&self) -> i32 {
        let result = self.interval.as_ref().map_or(0, SimpleInterval::hashCode);
        result
            .wrapping_mul(31)
            .wrapping_add(i32::from(self.isSnp()))
            .wrapping_mul(31)
            .wrapping_add(i32::from(self.isIndel()))
    }

    fn interval(&self) -> &SimpleInterval {
        self.interval
            .as_ref()
            .expect("MinimalVariant.interval is null")
    }

    pub fn toString(&self) -> String {
        self.to_string()
    }
}

impl Locatable for MinimalVariant {
    fn getContig(&self) -> Option<&str> {
        Some(self.interval().getContig())
    }
    fn getStart(&self) -> i32 {
        self.interval().getStart()
    }
    fn getEnd(&self) -> i32 {
        self.interval().getEnd()
    }
}

impl GATKVariant for MinimalVariant {
    fn isSnp(&self) -> bool {
        self.snp
    }
    fn isIndel(&self) -> bool {
        self.indel
    }
}

impl fmt::Display for MinimalVariant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "MinimalVariant -- interval({}:{}-{}), snp({}), indel({})",
            self.interval().getContig(),
            self.getStart(),
            self.getEnd(),
            self.isSnp(),
            self.isIndel()
        )
    }
}
