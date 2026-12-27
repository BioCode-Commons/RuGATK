//! A reference window yields one ASCII byte per base. The concrete reader
//! controls normalization, window trimming and the lifetime of borrowed data.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    reference_context_native::ReferenceContext,
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use std::borrow::Cow;

pub trait BasicReference {
    type Bases<'i>: AsRef<[u8]>;

    fn getBases<'i>(self, window: &'i SimpleInterval) -> HtsResult<Self::Bases<'i>>;
}

// ReferenceContext may lend a slice from its FASTA cache. Tie it to the
// exclusive reader borrow, not to the interval or to an intermediate copy.
impl<'r> BasicReference for &'r mut ReferenceContext {
    type Bases<'i> = Cow<'r, [u8]>;

    fn getBases<'i>(self, window: &'i SimpleInterval) -> HtsResult<Self::Bases<'i>> {
        ReferenceContext::getBases(self, window.getContig(), window.getStart(), window.getEnd())
    }
}

// ReferenceSparkSource owns the returned sequence and may borrow its interval.
impl<S: ReferenceSparkSource + ?Sized> BasicReference for &S {
    type Bases<'i> = ReferenceBases<'i>;

    fn getBases<'i>(self, window: &'i SimpleInterval) -> HtsResult<Self::Bases<'i>> {
        self.getReferenceBases(window)
    }
}
