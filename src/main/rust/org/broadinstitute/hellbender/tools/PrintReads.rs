//! PrintReads.java. Forward only reads that passed the ReadWalker filters.
use crate::{
    failure::HtsResult, gatk_read_writer::GATKReadWriter, read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) struct PrintReads;
impl SAMWriterReadWalker for PrintReads {
    const TOOL: &'static str = "PrintReads";
    fn new(
        _: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        Ok(Self)
    }

    fn apply(
        &mut self,
        writer: &mut impl GATKReadWriter,
        read: SAMRecord,
    ) -> HtsResult<()> {
        writer.addRead(read)
    }
}
