//! SAMFileGATKReadWriter.java, backed by the native SAMFileWriterFactory.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_read_writer::GATKReadWriter, queryname_sam::writer_error,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMRecord};

pub(crate) struct SAMFileGATKReadWriter<'a> {
    samWriter: FactorySAMFileWriter<'a>,
}

impl<'a> SAMFileGATKReadWriter<'a> {
    pub(crate) fn new(samWriter: FactorySAMFileWriter<'a>) -> Self {
        Self { samWriter }
    }
}

impl GATKReadWriter for SAMFileGATKReadWriter<'_> {
    #[inline]
    fn addRead(&mut self, read: SAMRecord) -> HtsResult<()> {
        // These walkers already own SAMRecords. SAMFileWriterImpl binds the
        // output header during prepare_alignment before checking sort order.
        self.samWriter.addAlignment(read).map_err(writer_error)
    }

    fn close(&mut self) -> HtsResult<()> {
        self.samWriter.close().map_err(writer_error)
    }
}
