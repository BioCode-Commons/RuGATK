//! Local, coordinate-sorted output of HaplotypeBAMWriter.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
    haplotype_bam_destination_native::{HaplotypeBAMDestination, HaplotypeReadSink},
    haplotype_bam_writer_native::{
        HaplotypeBAMWriter, WriterType, DEFAULT_HAPLOTYPE_READ_GROUP_ID,
    },
    queryname_sam::{exception, sam_error, writer_error},
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMFileHeader, SAMFileWriterFactory, SAMRecord,
};
use std::{borrow::Cow, path::Path, sync::Arc};

pub struct SAMFileDestination {
    destination: HaplotypeBAMDestination,
    writerHeader: Arc<SAMFileHeader>,
    samWriter: FactorySAMFileWriter<'static>,
}

impl SAMFileDestination {
    /// The enclosing tool installs the normal GATK BGZF policy, including
    /// --use-jdk-deflater. This destination never chooses an alternate codec.
    pub fn new(
        outPath: &Path,
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        sourceHeader: &SAMFileHeader,
        haplotypeReadGroupID: Option<&str>,
    ) -> HtsResult<Self> {
        let destination = HaplotypeBAMDestination::new(sourceHeader, haplotypeReadGroupID);
        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCompressionLevel(SAMJDK_COMPRESSION_LEVEL)
            .setCreateIndex(createBamOutIndex)
            .setCreateMd5File(createBamOutMD5)
            .setUseAsyncIo(true);
        // ReadUtils.createCommonSAMWriterFromFactory receives a null reference
        // for BAM-out, including when HC itself has a reference FASTA.
        if outPath.as_os_str().as_encoded_bytes().ends_with(b".cram") {
            return Err(Failure(
                2,
                "A reference file is required for writing CRAM files".into(),
            ));
        }
        let writerHeader = Arc::new(
            destination
                .getBAMOutputHeader()
                .tryClone()
                .map_err(|e| exception(e.className(), e))?,
        );
        let samWriter = factory
            .makeWriter(writerHeader.clone(), false, outPath, None)
            .map_err(writer_error)?;
        Ok(Self {
            destination,
            writerHeader,
            samWriter,
        })
    }
}

impl HaplotypeReadSink for SAMFileDestination {
    fn destination(&self) -> &HaplotypeBAMDestination {
        &self.destination
    }
    fn add(&mut self, read: Cow<'_, SAMRecord>) -> HtsResult<()> {
        // convertToSAMRecord binds the cloned writer header before enqueue.
        // Validate sequence names on the caller's thread, not at close.
        let mut record = read.into_owned();
        record
            .setHeaderStrict(self.writerHeader.clone())
            .map_err(sam_error)?;
        self.samWriter.addAlignment(record).map_err(writer_error)
    }
    fn close(&mut self) -> HtsResult<()> {
        self.samWriter.close().map_err(writer_error)
    }
}

impl HaplotypeBAMWriter<SAMFileDestination> {
    pub fn new(
        writerType: WriterType,
        outputPath: &Path,
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        sourceHeader: &SAMFileHeader,
    ) -> HtsResult<Self> {
        let id =
            (writerType != WriterType::NO_HAPLOTYPES).then_some(DEFAULT_HAPLOTYPE_READ_GROUP_ID);
        Ok(Self::withDestination(
            writerType,
            SAMFileDestination::new(
                outputPath,
                createBamOutIndex,
                createBamOutMD5,
                sourceHeader,
                id,
            )?,
        ))
    }
}
