//! Inclusive interval over a reference sequence or a borrowed assembly window.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;
use std::borrow::Cow;

pub struct ReferenceBases<'i, B = ReferenceSequence> {
    bases: B,
    interval: Cow<'i, SimpleInterval>,
}

pub trait ReferenceStorage {
    fn as_bases(&self) -> &[u8];
}

impl ReferenceStorage for ReferenceSequence {
    fn as_bases(&self) -> &[u8] {
        self.getBases()
    }
}

impl ReferenceStorage for &[u8] {
    fn as_bases(&self) -> &[u8] {
        self
    }
}

impl<'i, B: ReferenceStorage> ReferenceBases<'i, B> {
    pub fn new(bases: B, interval: &'i SimpleInterval) -> HtsResult<Self> {
        Self::withInterval(bases, Cow::Borrowed(interval))
    }

    pub(crate) fn withInterval(
        bases: B,
        interval: Cow<'i, SimpleInterval>,
    ) -> HtsResult<Self> {
        let length = bases.as_bases().len();
        if length != interval.size() as usize {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: interval must have same length as bases, {interval} {},{}",
                interval.size(), length
            )));
        }
        Ok(Self { bases, interval })
    }

    pub fn getInterval(&self) -> &SimpleInterval {
        self.interval.as_ref()
    }

    pub fn getSubset<'b>(
        &'b self,
        subsetInterval: &'b SimpleInterval,
    ) -> HtsResult<ReferenceBases<'b, &'b [u8]>> {
        if !self.interval.contains(Some(subsetInterval)) {
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Reference doesn't match input interval (asked for {subsetInterval} but we have {})",
                self.interval
            )));
        }
        let start = (subsetInterval.getStart() - self.interval.getStart()) as usize;
        let end = (subsetInterval.getEnd() - self.interval.getStart()) as usize;
        ReferenceBases::new(&self.bases.as_bases()[start..=end], subsetInterval)
    }
}

impl ReferenceBases<'_> {
    pub fn getBases(&self) -> &[u8] {
        self.bases.getBases()
    }
}

// Assembly windows borrow their data from the caller, even after a temporary
// ReferenceMemorySource has gone out of scope.
impl<'i> ReferenceBases<'i, &'i [u8]> {
    pub fn getBases(&self) -> &'i [u8] {
        self.bases
    }
}

impl<B: ReferenceStorage> AsRef<[u8]> for ReferenceBases<'_, B> {
    fn as_ref(&self) -> &[u8] {
        self.bases.as_bases()
    }
}
