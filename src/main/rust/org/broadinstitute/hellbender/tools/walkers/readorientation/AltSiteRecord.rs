//! Non-singleton alternate observations from CollectF1R2Counts.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, nucleotide::Nucleotide};
#[derive(Clone)]
pub struct AltSiteRecord {
    referenceContext: String,
    refCount: i32,
    altCount: i32,
    refF1R2: i32,
    altF1R2: i32,
    altAllele: Nucleotide,
}
impl AltSiteRecord {
    pub fn new(
        referenceContext: String,
        refCount: i32,
        altCount: i32,
        refF1R2: i32,
        altF1R2: i32,
        altAllele: Nucleotide,
    ) -> HtsResult<Self> {
        if !altAllele.isStandard() {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: altAllele must be one of {{A,C,G,T}} but got {}",altAllele.encodeAsString())));
        }
        Ok(Self {
            referenceContext,
            refCount,
            altCount,
            refF1R2,
            altF1R2,
            altAllele,
        })
    }
    pub fn getReferenceContext(&self) -> &str {
        &self.referenceContext
    }
    pub fn getRefCount(&self) -> i32 {
        self.refCount
    }
    pub fn getAltCount(&self) -> i32 {
        self.altCount
    }
    pub fn getRefF1R2(&self) -> i32 {
        self.refF1R2
    }
    pub fn getAltF1R2(&self) -> i32 {
        self.altF1R2
    }
    pub fn getDepth(&self) -> i32 {
        self.refCount.wrapping_add(self.altCount)
    }
    pub fn getAltAllele(&self) -> Nucleotide {
        self.altAllele
    }
    pub fn getReverseComplementOfRecord(&self) -> HtsResult<Self> {
        let rc = ruhtsjdk::htsjdk::samtools::util::SequenceUtil::reverseComplement(&self.referenceContext);
        if rc <= self.referenceContext {
            Self::new(rc, self.refCount, self.altCount, self.refCount.wrapping_sub(self.refF1R2),
                self.altCount.wrapping_sub(self.altF1R2), self.altAllele.complement())
        } else {
            Err(Failure(3,"java.lang.IllegalStateException: for consistency, don't make the revcomp record of a canonical reference context".into()))
        }
    }
}
