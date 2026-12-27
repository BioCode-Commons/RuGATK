#![allow(non_snake_case)]
use crate::{
    multi_level_collector::{MakeArg, MultiLevelCollector},
    sam_record_and_reference::SAMRecordAndReference,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMRecord};

pub type SAMRecordAndReferenceMultiLevelCollector<C, F> =
    MultiLevelCollector<C, F, RecordAndReferenceArg>;

#[derive(Default)]
pub struct RecordAndReferenceArg;

impl MakeArg for RecordAndReferenceArg {
    type Arg<'r> = SAMRecordAndReference<'r>;

    fn makeArg<'r>(
        &mut self,
        samRec: &'r SAMRecord,
        refSeq: Option<&'r ReferenceSequence>,
    ) -> Self::Arg<'r> {
        SAMRecordAndReference::new(samRec, refSeq)
    }
}
