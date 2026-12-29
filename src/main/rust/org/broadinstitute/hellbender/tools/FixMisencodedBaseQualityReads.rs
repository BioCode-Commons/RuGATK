//! FixMisencodedBaseQualityReads.java. Transform each accepted read in order.
use crate::{
    failure::HtsResult,
    gatk_read_writer::GATKReadWriter,
    misencoded_base_quality_read_transformer_native::MisencodedBaseQualityReadTransformer,
    read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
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
        writer: &mut impl GATKReadWriter,
        read: SAMRecord,
    ) -> HtsResult<()> {
        writer.addRead(self.transform.apply(read)?)
    }
}
