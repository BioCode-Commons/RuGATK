//! Local execution of the GATK paired BWA and duplicate marking pipeline.
#![allow(non_snake_case)]
use crate::{
    bwa_mem_index_cache::BwaMemIndex,
    bwa_spark::{instanceMain, LocalAlignmentJob},
    failure::HtsResult,
    mark_duplicates_spark::{self, Options},
    mark_duplicates_spark_arguments::ARGUMENTS,
    variant_walker::native::report,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{process::ExitCode, sync::Arc};

pub struct BwaAndMarkDuplicatesPipelineSpark {
    markDuplicatesSparkArgumentCollection: Options,
}

impl BwaAndMarkDuplicatesPipelineSpark {
    pub fn requiresReads(&self) -> bool {
        true
    }

    pub fn requiresReference(&self) -> bool {
        true
    }
}

impl LocalAlignmentJob for BwaAndMarkDuplicatesPipelineSpark {
    const TOOL: &'static str = "BwaAndMarkDuplicatesPipelineSpark";
    const EXTRA_ARGS: &'static [Spec<'static>] = &ARGUMENTS;
    // This pipeline accepts the BWA argument collection but always calls
    // alignPaired. Its inherited WellformedReadFilter runs after alignment.
    const ALWAYS_PAIRED: bool = true;
    const DEFAULT_FILTERS: &'static [&'static str] = &["WellformedReadFilter"];
    const SORT_TO_HEADER: bool = true;

    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            markDuplicatesSparkArgumentCollection: Options::forAlignment(args)?,
        })
    }

    fn runTool(
        &mut self,
        args: &ParsedArguments<'_>,
        header: &SAMFileHeader,
        records: &mut [SAMRecord],
    ) -> HtsResult<()> {
        // alignPaired requires a queryname-sorted header. No second grouping
        // pass is needed within the input partition. The standalone tool's
        // removal, metrics and coordinate sort are outside mark().
        mark_duplicates_spark::mark(
            records,
            &[records.len()],
            header,
            &mut self.markDuplicatesSparkArgumentCollection,
            args,
        )
    }
}

/// The resolver supplies an already validated BWA index for this reference.
pub fn run_local(
    argv: &[String],
    resolve: impl FnOnce(&str) -> HtsResult<Arc<BwaMemIndex>>,
) -> ExitCode {
    report(instanceMain::<BwaAndMarkDuplicatesPipelineSpark>(argv, resolve))
}
