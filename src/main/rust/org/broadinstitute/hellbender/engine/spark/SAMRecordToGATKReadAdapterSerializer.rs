//! The native read adapter uses HTSJDK's SAMRecord directly. Both Spark
//! serializers use the same headerless payload and clear the same indices.
#![allow(non_snake_case)]
use crate::{failure::HtsResult,sam_record_serializer::SAMRecordSerializer};
use ruhtsjdk::htsjdk::samtools::{BAMRecord,SAMRecord};
use std::io::{Read,Write};

#[derive(Default)]
pub struct SAMRecordToGATKReadAdapterSerializer {
    serializer: SAMRecordSerializer,
}
impl SAMRecordToGATKReadAdapterSerializer {
    pub fn new() -> Self { Self::default() }

    pub fn write(&mut self,output: &mut impl Write,record: &mut SAMRecord) -> HtsResult<()> {
        self.serializer.write(output,record)
    }

    pub fn read(&self,input: &mut impl Read) -> HtsResult<BAMRecord> {
        self.serializer.read(input)
    }
}
