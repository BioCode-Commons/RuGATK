//! Owned raw HTSJDK bases and their inclusive reference interval.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;
use std::borrow::Cow;

pub struct ReferenceBases<'i> {
    bases: ReferenceSequence,
    interval: Cow<'i, SimpleInterval>,
}

impl<'i> ReferenceBases<'i> {
    pub fn new(bases: ReferenceSequence, interval: &'i SimpleInterval) -> HtsResult<Self> {
        Self::withInterval(bases, Cow::Borrowed(interval))
    }

    pub(crate) fn withInterval(
        bases: ReferenceSequence,
        interval: Cow<'i, SimpleInterval>,
    ) -> HtsResult<Self> {
        if bases.length() != interval.size() {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: interval must have same length as bases, {interval} {},{}",
                interval.size(), bases.length()
            )));
        }
        Ok(Self { bases, interval })
    }

    pub fn getBases(&self) -> &[u8] {
        self.bases.getBases()
    }

    pub fn getInterval(&self) -> &SimpleInterval {
        self.interval.as_ref()
    }
}

impl AsRef<[u8]> for ReferenceBases<'_> {
    fn as_ref(&self) -> &[u8] {
        self.getBases()
    }
}
