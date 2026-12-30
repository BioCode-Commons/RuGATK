//! Read corrections own changed records and borrow unchanged input records.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::ops::Deref;

pub enum CorrectedRead<'a> {
    Original(&'a SAMRecord),
    Changed(Box<SAMRecord>),
}
impl Deref for CorrectedRead<'_> {
    type Target = SAMRecord;
    fn deref(&self) -> &Self::Target {
        match self { Self::Original(read) => read, Self::Changed(read) => read }
    }
}
impl CorrectedRead<'_> {
    pub fn isOriginal(&self) -> bool { matches!(self, Self::Original(_)) }
}

pub trait ReadErrorCorrector {
    fn correctReads<'a>(&mut self, reads: &'a [SAMRecord]) -> HtsResult<Vec<CorrectedRead<'a>>>;
}
