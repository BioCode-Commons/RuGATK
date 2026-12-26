//! FixMisencodedBaseQualityReads.java. Transform each accepted read in order.
use crate::{
    failure::HtsResult,
    misencoded_base_quality_read_transformer_native::MisencodedBaseQualityReadTransformer,
    queryname_sam::writer_error, read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) struct FixMisencodedBaseQualityReads {
    transform: MisencodedBaseQualityReadTransformer,
}

impl SAMWriterReadWalker for FixMisencodedBaseQualityReads {
    const TOOL: &'static str = "FixMisencodedBaseQualityReads";

    fn new(_: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            transform: MisencodedBaseQualityReadTransformer,
        })
    }

    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        read: SAMRecord,
    ) -> HtsResult<()> {
        writer
            .addAlignment(self.transform.apply(read)?)
            .map_err(writer_error)
    }
}
