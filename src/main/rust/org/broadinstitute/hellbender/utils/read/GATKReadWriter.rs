//! GATKReadWriter.java. A writer takes ownership of each accepted read.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) trait GATKReadWriter {
    fn addRead(&mut self, read: SAMRecord) -> HtsResult<()>;
    fn close(&mut self) -> HtsResult<()>;
}
