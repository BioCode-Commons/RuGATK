//! ReadWalker for applying a previously computed base recalibration report.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_arguments::ApplyBQSRArgumentCollection,
    bqsr_read_transformer::BQSRReadTransformer,
    failure::HtsResult,
    queryname_sam::{createSAMWriter, exception, writer_error},
    read_walker_native::sam::{run_sam, traverse_sam},
    recalibration_report::RecalibrationReport,
};
use ruhtsjdk::htsjdk::samtools::{FactorySAMFileWriter, SAMFileHeader, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{ffi::OsString, process::ExitCode, sync::Arc};

pub(crate) struct ApplyBQSR {
    outputWriter: FactorySAMFileWriter<'static>,
    transformer: BQSRReadTransformer,
    writerFailed: bool,
}
impl ApplyBQSR {
    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let mut fields = crate::apply_bqsr_spark::ARGUMENTS.to_vec();
        fields.extend(crate::apply_bqsr_arguments::ARGUMENTS);
        fields.extend(crate::apply_bqsr_unique_arguments::ARGUMENTS);
        run_sam(args, false, &fields, |args| {
            let options = ApplyBQSRArgumentCollection::new(args)?;
            traverse_sam(
                args,
                &["WellformedReadFilter"],
                |header| Self::onTraversalStart(header, args, options),
                Self::apply,
                Self::closeTool,
            )
        })
    }

    fn makePostReadFilterTransformer(
        header: &SAMFileHeader,
        args: &ParsedArguments,
        options: ApplyBQSRArgumentCollection,
    ) -> HtsResult<BQSRReadTransformer> {
        let table = args
            .get("bqsr-recal-file")
            .ok_or("Missing recalibration table")?;
        let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(table)?;
        let report = RecalibrationReport::new(&bytes)?;
        // The writer has already round-tripped the entire input header.
        // The transformer only looks up read groups by ID. Preserve their
        // order and lookup rules without parsing the sequence dictionary twice.
        let mut groups = SAMFileHeader::new();
        groups.setReadGroups(header.getReadGroups().iter().cloned());
        BQSRReadTransformer::new(Arc::new(groups), report, options)
    }

    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &ParsedArguments,
        options: ApplyBQSRArgumentCollection,
    ) -> HtsResult<Self> {
        let out = header.tryClone().map_err(|e| exception(e.className(), e))?;
        let mut outputWriter = createSAMWriter("ApplyBQSR", true, out, args)?;
        // ReadWalker builds the post-filter after opening the writer. Even a
        // bad report therefore leaves a finalized empty alignment and index.
        let validated = outputWriter.getFileHeader().unwrap_or(header);
        let transformer = match Self::makePostReadFilterTransformer(validated, args, options) {
            Ok(transformer) => transformer,
            Err(error) => {
                outputWriter.close().map_err(writer_error)?;
                return Err(error);
            }
        };
        Ok(Self {
            outputWriter,
            transformer,
            writerFailed: false,
        })
    }

    fn apply(&mut self, mut read: SAMRecord) -> HtsResult<()> {
        self.transformer.apply(&mut read)?;
        self.outputWriter.addAlignment(read).map_err(|error| {
            self.writerFailed = true;
            writer_error(error)
        })
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        // Like the other SAM writer walkers, abandon a pending block on a
        // failed addAlignment, but finalize any successfully transformed prefix.
        if self.writerFailed {
            Ok(())
        } else {
            self.outputWriter.close().map_err(writer_error)
        }
    }
}
