//! Reference and alternate counts at an interval, as used by CollectAllelicCounts.
#![allow(non_snake_case)]
use crate::{nucleotide::Nucleotide, simple_interval::SimpleInterval};
use std::sync::Arc;
#[derive(Clone, Debug)]
pub struct AllelicCount {
    interval: Arc<SimpleInterval>,
    refReadCount: i32,
    altReadCount: i32,
    refNucleotide: Nucleotide,
    altNucleotide: Nucleotide,
}
impl AllelicCount {
    pub fn new(
        interval: Option<Arc<SimpleInterval>>,
        refReadCount: i32,
        altReadCount: i32,
        refNucleotide: Option<Nucleotide>,
        altNucleotide: Option<Nucleotide>,
    ) -> Result<Self, &'static str> {
        let interval = interval.ok_or("Null object is not allowed here.")?;
        if refReadCount < 0 || altReadCount < 0 {
            return Err("Can't construct AllelicCount with negative read counts.");
        }
        let refNucleotide = refNucleotide.ok_or("Null object is not allowed here.")?;
        let altNucleotide = altNucleotide.ok_or("Null object is not allowed here.")?;
        Ok(Self {
            interval,
            refReadCount,
            altReadCount,
            refNucleotide,
            altNucleotide,
        })
    }
    pub fn fromCounts(
        interval: Option<Arc<SimpleInterval>>,
        refReadCount: i32,
        altReadCount: i32,
    ) -> Result<Self, &'static str> {
        Self::new(
            interval,
            refReadCount,
            altReadCount,
            Some(Nucleotide::N),
            Some(Nucleotide::N),
        )
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub fn getRefReadCount(&self) -> i32 {
        self.refReadCount
    }
    pub fn getAltReadCount(&self) -> i32 {
        self.altReadCount
    }
    pub fn getRefNucleotide(&self) -> Nucleotide {
        self.refNucleotide
    }
    pub fn getAltNucleotide(&self) -> Nucleotide {
        self.altNucleotide
    }
    pub fn getTotalReadCount(&self) -> i32 {
        self.altReadCount.wrapping_add(self.refReadCount)
    }
    pub fn getAlternateAlleleFraction(&self) -> f64 {
        let total = self.getTotalReadCount();
        if total == 0 {
            0.0
        } else {
            f64::from(self.altReadCount) / f64::from(total)
        }
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        let Some(other) = other else { return false };
        if self.interval != other.interval
            || self.refReadCount != other.refReadCount
            || self.altReadCount != other.altReadCount
        {
            return false;
        }
        let bases = (self.refNucleotide, self.altNucleotide);
        let theirs = (other.refNucleotide, other.altNucleotide);
        let unknown = (Nucleotide::N, Nucleotide::N);
        bases == unknown || theirs == unknown || bases == theirs
    }
    pub fn hashCode(&self) -> i32 {
        self.interval
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.refReadCount)
            .wrapping_mul(31)
            .wrapping_add(self.altReadCount)
    }
    pub fn toString(&self) -> String {
        format!("AllelicCount{{interval={}, refReadCount={}, altReadCount={}, refNucleotide={}, altNucleotide={}}}",self.interval.toString(),self.refReadCount,self.altReadCount,self.refNucleotide.encodeAsString(),self.altNucleotide.encodeAsString())
    }
}

impl std::fmt::Display for AllelicCount {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.toString())
    }
}
impl crate::simple_interval::Locatable for AllelicCount {
    fn contains(&self, other: &SimpleInterval) -> bool {
        <SimpleInterval as crate::simple_interval::Locatable>::contains(&self.interval, other)
    }
    fn getContig(&self) -> Option<&str> {
        Some(self.interval.getContig())
    }
    fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
}
