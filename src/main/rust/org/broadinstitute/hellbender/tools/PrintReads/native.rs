//! PrintReads.java. Forward only reads that passed the ReadWalker filters.
use crate::{
    failure::HtsResult, queryname_sam::writer_error, read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMRecord};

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
        writer: &mut FactorySAMFileWriter<'static>,
        read: SAMRecord,
    ) -> HtsResult<()> {
        writer.addAlignment(read).map_err(writer_error)
    }
}
