//! UnmarkDuplicates.java. Only clear the duplicate bit after filtering.
use crate::{
    failure::HtsResult, queryname_sam::writer_error, read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMRecord};

pub(crate) struct UnmarkDuplicates;
impl SAMWriterReadWalker for UnmarkDuplicates {
    const TOOL: &'static str = "UnmarkDuplicates";

    const DEFAULT_READ_FILTERS: &'static [&'static str] = &["AllowAllReadsReadFilter"];
    fn new(
        _: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        Ok(Self)
    }

    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        mut read: SAMRecord,
    ) -> HtsResult<()> {
        read.setDuplicateReadFlag(false);
        writer.addAlignment(read).map_err(writer_error)
    }
}
