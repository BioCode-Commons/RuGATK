//! Pull interface over the positional sampler. Do not score or copy a
//! read until the preceding reservoir has been drained in replacement order.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, positional_downsampler_native::PositionalDownsampler};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct ReadsDownsamplingIterator<'a> {
    iter: std::slice::Iter<'a, SAMRecord>,
    downsampler: Option<PositionalDownsampler<'a>>,
    done: bool,
}
impl<'a> ReadsDownsamplingIterator<'a> {
    pub fn new(reads: &'a [SAMRecord], downsampler: Option<PositionalDownsampler<'a>>) -> Self {
        Self {
            iter: reads.iter(),
            downsampler,
            done: false,
        }
    }
}
impl<'a> Iterator for ReadsDownsamplingIterator<'a> {
    type Item = HtsResult<&'a SAMRecord>;
    fn next(&mut self) -> Option<Self::Item> {
        let Some(sampler) = self.downsampler.as_mut() else {
            return self.iter.next().map(Ok);
        };
        loop {
            if let Some(read) = sampler.nextFinalized() {
                return Some(Ok(read));
            }
            if self.done {
                return None;
            }
            let result = if let Some(read) = self.iter.next() {
                sampler.submit(read)
            } else {
                self.done = true;
                sampler.signalEndOfInput()
            };
            if let Err(e) = result {
                self.done = true;
                return Some(Err(e));
            }
        }
    }
}
