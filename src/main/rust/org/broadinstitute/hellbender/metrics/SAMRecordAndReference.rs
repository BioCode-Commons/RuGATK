#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMRecord};

#[derive(Clone, Copy)]
pub struct SAMRecordAndReference<'r> {
    samRec: &'r SAMRecord,
    refSeq: Option<&'r ReferenceSequence>,
}

impl<'r> SAMRecordAndReference<'r> {
    pub fn new(samRec: &'r SAMRecord, refSeq: Option<&'r ReferenceSequence>) -> Self {
        Self { samRec, refSeq }
    }

    pub fn getSamRecord(&self) -> &'r SAMRecord {
        self.samRec
    }

    pub fn getReferenceSequence(&self) -> Option<&'r ReferenceSequence> {
        self.refSeq
    }
}
