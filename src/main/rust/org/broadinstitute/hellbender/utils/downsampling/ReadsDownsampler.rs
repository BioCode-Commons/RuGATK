//! Optional ordering requirements for a stream of reads.
#![allow(non_snake_case)]

use crate::{downsampler::Downsampler, failure::HtsResult};

pub trait ReadsDownsampler<R>: Downsampler<R> {
    fn requiresCoordinateSortOrder(&self) -> bool;
    fn signalNoMoreReadsBefore(&mut self, read: Option<&R>) -> HtsResult<()>;
}
