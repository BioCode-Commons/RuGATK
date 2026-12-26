//! Local ReadWalker implementation of the first pass of BQSR.
#![allow(non_snake_case)]
use crate::{
    base_recalibration_engine::native::{BaseRecalibrationEngine, Execution},
    failure::HtsResult,
    feature_context_native::FeatureContext,
    queryname_sam::exception,
    read_walker_native::sam::{run_sam, traverse_sam},
    recalibration_arguments::RecalibrationArgumentCollection,
    reference_context_native::ReferenceContext,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsString,
    io::{BufWriter, Write},
    process::ExitCode,
};

pub(crate) fn getStandardBQSRReadFilterList() -> &'static [&'static str] {
    &[
        "MappingQualityNotZeroReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "WellformedReadFilter",
    ]
}

struct BaseRecalibrator<'a> {
    engine: BaseRecalibrationEngine<'a>,
    reference: ReferenceContext,
    knownSites: FeatureContext,
}

impl<'a> BaseRecalibrator<'a> {
    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &ParsedArguments,
        options: &'a RecalibrationArgumentCollection,
    ) -> HtsResult<Self> {
        let input =
            HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
        let reference = ReferenceContext::new(input.toPath().map_err(user)?)?;
        let knownSites = FeatureContext::forReads(args, header, &reference)?;
        let engine = BaseRecalibrationEngine::new(options, header, Execution::ReadWalker)?;
        Ok(Self {
            engine,
            reference,
            knownSites,
        })
    }

    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        let known = self.knownSites.getValues(&read)?;
        self.engine.processRead(read, &mut self.reference, known)
    }

    fn onTraversalSuccess(self, output: &str) -> HtsResult<()> {
        let report = self.engine.finalizeData()?;
        let destination = HtsPath::new(output).map_err(|e| exception(e.className(), e))?;
        let mut out = BufWriter::new(
            destination
                .getOutputStream()
                .map_err(|e| exception(e.className(), e))?,
        );
        report
            .print(&mut out)
            .and_then(|_| out.flush())
            .map_err(user)?;
        self.reference.close()?;
        self.knownSites.close()?;
        println!("Tool returned:\nSUCCESS");
        Ok(())
    }
}
pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    let mut specs = vec![Spec::new("known-sites", "", false, true)
        .required()
        .taggable()];
    specs.extend(crate::recalibration_arguments::ARGUMENTS);
    run_sam(argv, super::requiresReference(), &specs, |args| {
        let mut options = RecalibrationArgumentCollection::new(args)?;
        if options.FORCE_PLATFORM.is_some() {
            options.DEFAULT_PLATFORM = options.FORCE_PLATFORM.clone();
        }
        let mut state = None;
        let destination = &mut state;
        let options = &options;
        // The read walker closes its input on both success and failure.
        // A report may only be created after a successful traversal.
        traverse_sam(
            args,
            getStandardBQSRReadFilterList(),
            move |header| {
                Ok(destination.insert(BaseRecalibrator::onTraversalStart(header, args, options)?))
            },
            |tool, read| tool.apply(read),
            |_| Ok(()),
        )?;
        state
            .ok_or("Missing recalibration engine")?
            .onTraversalSuccess(args.get("output").ok_or("Missing output")?)
    })
}
