//! RevertBaseQualityScores.java. Preserve the OQ attribute when restoring qualities.
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{sam_error, writer_error},
    read_utils_native::getOriginalBaseQualities,
    read_walker_native::sam::SAMWriterReadWalker,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) struct RevertBaseQualityScores;

impl SAMWriterReadWalker for RevertBaseQualityScores {
    const TOOL: &'static str = "RevertBaseQualityScores";
    const DEFAULT_READ_FILTERS: &'static [&'static str] = &["AllowAllReadsReadFilter"];

    fn new(_: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self)
    }

    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        mut read: SAMRecord,
    ) -> HtsResult<()> {
        let Some(qualities) = getOriginalBaseQualities(&read)? else {
            let name = read.tryGetReadName().map_err(sam_error)?.unwrap_or("null");
            return Err(Failure(2, format!(
                "RevertQualityScores can only be applied to SAM/BAM files with original quality scores, caused by read: {name}"
            )));
        };
        read.setBaseQualitiesArray(qualities);
        writer.addAlignment(read).map_err(writer_error)
    }
}
