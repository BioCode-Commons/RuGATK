#![allow(non_snake_case)]
use crate::multi_level_collector::{MakeArg, MultiLevelCollector};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMRecord};

pub type SAMRecordMultiLevelCollector<C, F> = MultiLevelCollector<C, F, RecordArg>;

#[derive(Default)]
pub struct RecordArg;

impl MakeArg for RecordArg {
    type Arg<'r> = &'r SAMRecord;

    fn makeArg<'r>(
        &mut self,
        samRec: &'r SAMRecord,
        _refSeq: Option<&'r ReferenceSequence>,
    ) -> Self::Arg<'r> {
        samRec
    }
}
