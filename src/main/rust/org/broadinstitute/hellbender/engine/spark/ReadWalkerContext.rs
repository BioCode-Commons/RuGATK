//! A read is retained by the partition; neither the read nor its feature
//! source is cloned to hand a context to the consumer.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, reference_context_native::ReferenceContext, simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::borrow::Cow;
pub struct ReadWalkerContext<'a, 'r, F> {
    read: &'a SAMRecord,
    interval: Option<SimpleInterval>,
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
}
impl<'a, 'r, F> ReadWalkerContext<'a, 'r, F> {
    pub fn new(
        read: &'a SAMRecord,
        interval: Option<SimpleInterval>,
        reference: Option<&'r mut ReferenceContext>,
        features: Option<&'r mut F>,
    ) -> Self {
        Self {
            read,
            interval,
            reference,
            features,
        }
    }
    pub fn getRead(&self) -> &'a SAMRecord {
        self.read
    }
    pub fn getReferenceContext(&mut self) -> ReadReferenceContext<'_> {
        ReadReferenceContext {
            interval: self.interval.as_ref(),
            reference: self.reference.as_deref_mut(),
        }
    }
    pub fn getFeatureContext(&mut self) -> ReadFeatureContext<'_, F> {
        ReadFeatureContext {
            interval: self.interval.as_ref(),
            source: self.features.as_deref_mut(),
        }
    }
}
pub struct ReadReferenceContext<'a> {
    pub(crate) interval: Option<&'a SimpleInterval>,
    pub(crate) reference: Option<&'a mut ReferenceContext>,
}
impl ReadReferenceContext<'_> {
    pub fn getInterval(&self) -> Option<&SimpleInterval> {
        self.interval
    }
    pub fn hasBackingDataSource(&self) -> bool {
        self.reference.is_some()
    }
    pub fn getBases(&mut self) -> HtsResult<Cow<'_, [u8]>> {
        match (self.interval, self.reference.as_deref_mut()) {
            (Some(loc), Some(reference)) => {
                reference.getBases(loc.getContig(), loc.getStart(), loc.getEnd())
            }
            _ => Ok(Cow::Borrowed(&[])),
        }
    }
}
pub struct ReadFeatureContext<'a, F> {
    pub(crate) interval: Option<&'a SimpleInterval>,
    pub source: Option<&'a mut F>,
}
impl<F> ReadFeatureContext<'_, F> {
    pub fn getInterval(&self) -> Option<&SimpleInterval> {
        self.interval
    }
    pub fn hasBackingDataSource(&self) -> bool {
        self.source.is_some()
    }
}
