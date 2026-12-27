//! Plot the original standardized and denoised copy ratios and report MAD changes.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{getCanonicalPath, getValidatedMetadata, illegalArgument},
    copy_number_sample_metadata::SampleMetadata,
    copy_number_standard_argument::{
        DENOISED_COPY_RATIOS_FILE_LONG_NAME, STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME,
    },
    copy_ratio_collection::CopyRatioCollection,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    model_segments::ModelSegmentsData,
    plotting_utils::{self, Contigs, PlotOptions},
    r_script_executor::RScriptExecutor,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{ffi::OsStr, path::Path, process::ExitCode};

const PLOT_DENOISED_COPY_RATIOS_R_SCRIPT: &str = "PlotDenoisedCopyRatios.R";
const FIELDS: &[Spec<'static>] = &[
    Spec::new(STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME, "", false, false).required(),
    Spec::new(DENOISED_COPY_RATIOS_FILE_LONG_NAME, "", false, false).required(),
];

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    plotting_utils::run(args, FIELDS, doWork)
}

fn doWork(args: &ParsedArguments, options: &PlotOptions) -> HtsResult<()> {
    let standardized = args.get(STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME)
        .ok_or("Missing standardized copy ratios")?;
    let denoised = args.get(DENOISED_COPY_RATIOS_FILE_LONG_NAME)
        .ok_or("Missing denoised copy ratios")?;
    options.validateArguments(&[Some(standardized), Some(denoised)])?;

    let x = ModelSegmentsData::readFile(standardized, CopyRatioCollection::fromFile)?;
    let y = ModelSegmentsData::readFile(denoised, CopyRatioCollection::fromFile)?;
    if !x.getRecords().iter().map(|r| r.getInterval())
        .eq(y.getRecords().iter().map(|r| r.getInterval())) {
        return Err(illegalArgument("Intervals in input files must be identical."));
    }
    let metadata = getValidatedMetadata([Some(x.getMetadata()), Some(y.getMetadata())])?;
    let contigs = options.getContigLengthMap(metadata.getSequenceDictionary())?;
    contigs.validateContigs(x.getRecords(), standardized)?;
    contigs.validateContigs(y.getRecords(), denoised)?;
    writeDenoisingPlots(
        options, metadata.getSampleName(), &contigs, Path::new(standardized), Path::new(denoised),
    )
}

fn writeDenoisingPlots(
    options: &PlotOptions, sampleName: &str, contigs: &Contigs,
    standardized: &Path, denoised: &Path,
) -> HtsResult<()> {
    let mut out = getCanonicalPath(options.outputDir)?;
    if !out.ends_with('/') { out.push('/'); }
    let mut executor = plotting_utils::executor();
    executor.addScript(PLOT_DENOISED_COPY_RATIOS_R_SCRIPT, include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/plotting/PlotDenoisedCopyRatios.R"
    )));
    executor.addArgs([
        format!("--sample_name={sampleName}"),
        format!("--standardized_copy_ratios_file={}", getCanonicalPath(standardized)?),
        format!("--denoised_copy_ratios_file={}", getCanonicalPath(denoised)?),
        format!("--contig_names={}", contigs.namesArg),
        format!("--contig_lengths={}", contigs.lengthsArg),
        format!("--maximum_copy_ratio={}", double::toString(options.maxCopyRatio)),
        format!("--point_size_copy_ratio={}", double::toString(options.pointSizeCopyRatio)),
        format!("--output_dir={out}"),
        format!("--output_prefix={}", options.outputPrefix),
    ]);
    executor.exec(options.tmp).map_err(RScriptExecutor::messageOnly)?;
    Ok(())
}
