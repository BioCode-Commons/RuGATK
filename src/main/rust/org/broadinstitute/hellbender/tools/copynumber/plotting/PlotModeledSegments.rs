//! Validate per-contig point totals and plot modeled segments in dictionary order.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::{getCanonicalPath, getValidatedMetadata, illegalArgument},
    copy_number_sample_metadata::SampleMetadata,
    copy_number_standard_argument::{
        ALLELIC_COUNTS_FILE_LONG_NAME, DENOISED_COPY_RATIOS_FILE_LONG_NAME, SEGMENTS_FILE_LONG_NAME,
    },
    copy_ratio_collection::CopyRatioCollection,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    model_segments::ModelSegmentsData,
    modeled_segment::ModeledSegment,
    modeled_segment_collection::ModeledSegmentCollection,
    plotting_utils::{self, Contigs, PlotOptions, POINT_SIZE_ALLELE_FRACTION_LONG_NAME},
    r_script_executor::RScriptExecutor,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{collections::HashMap, ffi::OsStr, path::Path, process::ExitCode};

const PLOT_MODELED_SEGMENTS_R_SCRIPT: &str = "PlotModeledSegments.R";
const MODELED_SEGMENTS_PLOT_FILE_SUFFIX: &str = ".modeled.png";
const FIELDS: &[Spec<'static>] = &[
    Spec::new(DENOISED_COPY_RATIOS_FILE_LONG_NAME, "", false, false),
    Spec::new(ALLELIC_COUNTS_FILE_LONG_NAME, "", false, false),
    Spec::new(SEGMENTS_FILE_LONG_NAME, "", false, false).required(),
    Spec::new(POINT_SIZE_ALLELE_FRACTION_LONG_NAME, "", false, false),
];

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    plotting_utils::run(args, FIELDS, doWork)
}

struct PlotModeledSegments<'a> {
    denoised: Option<&'a str>,
    allelic: Option<&'a str>,
    modeled: &'a str,
}

fn doWork(args: &ParsedArguments, options: &PlotOptions) -> HtsResult<()> {
    let inputs = PlotModeledSegments {
        denoised: args.get(DENOISED_COPY_RATIOS_FILE_LONG_NAME),
        allelic: args.get(ALLELIC_COUNTS_FILE_LONG_NAME),
        modeled: args.get(SEGMENTS_FILE_LONG_NAME).ok_or("Missing modeled segments")?,
    };
    inputs.validateArguments(options)?;
    let denoised = inputs.denoised.map(|file| {
        ModelSegmentsData::readFile(file, CopyRatioCollection::fromFile)
    }).transpose()?;
    let allelic = inputs.allelic.map(|file| {
        ModelSegmentsData::readFile(file, AllelicCountCollection::fromFile)
    }).transpose()?;
    let modeled = ModelSegmentsData::readFile(inputs.modeled, ModeledSegmentCollection::fromFile)?;
    let metadata = getValidatedMetadata([
        Some(modeled.getMetadata()),
        denoised.as_ref().map(|c| c.getMetadata()),
        allelic.as_ref().map(|c| c.getMetadata()),
    ])?;
    if let Some(cr) = &denoised {
        validateNumPointsPerContig(
            modeled.getRecords(), ModeledSegment::getNumPointsCopyRatio,
            cr.getRecords().iter().map(|c| c.getContig()),
            "Number of denoised-copy-ratio points in input modeled-segments file is inconsistent with that in input denoised-copy-ratios file.",
        )?;
    }
    if let Some(af) = &allelic {
        validateNumPointsPerContig(
            modeled.getRecords(), ModeledSegment::getNumPointsAlleleFraction,
            af.getRecords().iter().map(|c| c.getContig()),
            "Number of allelic-count points in input modeled-segments file is inconsistent with that in input heterozygous allelic-counts file.",
        )?;
    }
    let contigs = options.getContigLengthMap(metadata.getSequenceDictionary())?;
    if let Some((cr, file)) = denoised.as_ref().zip(inputs.denoised) {
        contigs.validateContigs(cr.getRecords(), file)?;
    }
    if let Some((af, file)) = allelic.as_ref().zip(inputs.allelic) {
        contigs.validateContigs(af.getRecords(), file)?;
    }
    contigs.validateContigs(modeled.getRecords(), inputs.modeled)?;
    let outputFile = options.outputDir.join(format!(
        "{}{MODELED_SEGMENTS_PLOT_FILE_SUFFIX}", options.outputPrefix.trim_start_matches('/')
    ));
    inputs.writeModeledSegmentsPlot(options, metadata.getSampleName(), &contigs, &outputFile)
}

fn validateNumPointsPerContig<'a>(
    segments: &'a [ModeledSegment],
    numPoints: fn(&ModeledSegment) -> i32,
    points: impl Iterator<Item = &'a str>,
    error: &str,
) -> HtsResult<()> {
    // Java compares only keys present in modeledSegments. A missing input
    // contig matches if the sum of points for its modeled segments is zero.
    let mut counts = HashMap::new();
    for segment in segments {
        let value = counts.entry(segment.getContig()).or_insert(0_i32);
        *value = value.wrapping_add(numPoints(segment));
    }
    for name in points {
        if let Some(value) = counts.get_mut(name) {
            *value = value.wrapping_sub(1);
        }
    }
    if counts.values().any(|v| *v != 0) { return Err(illegalArgument(error)); }
    Ok(())
}

impl PlotModeledSegments<'_> {
    fn validateArguments(&self, options: &PlotOptions) -> HtsResult<()> {
        if self.denoised.is_none() && self.allelic.is_none() {
            return Err(illegalArgument("Must provide at least a denoised-copy-ratios file or an allelic-counts file."));
        }
        options.validateArguments(&[self.denoised, self.allelic, Some(self.modeled)])
    }

    fn writeModeledSegmentsPlot(
        &self, options: &PlotOptions, sampleName: &str, contigs: &Contigs, outputFile: &Path,
    ) -> HtsResult<()> {
        let mut executor = plotting_utils::executor();
        executor.addScript(PLOT_MODELED_SEGMENTS_R_SCRIPT, include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/plotting/PlotModeledSegments.R"
        )));
        let optional = |file: Option<&str>| {
            file.map(|f| getCanonicalPath(Path::new(f))).transpose()
                .map(|value| value.unwrap_or_else(|| "null".into()))
        };
        executor.addArgs([
            format!("--sample_name={sampleName}"),
            format!("--denoised_copy_ratios_file={}", optional(self.denoised)?),
            format!("--allelic_counts_file={}", optional(self.allelic)?),
            format!("--modeled_segments_file={}", getCanonicalPath(Path::new(self.modeled))?),
            format!("--contig_names={}", contigs.namesArg),
            format!("--contig_lengths={}", contigs.lengthsArg),
            format!("--maximum_copy_ratio={}", double::toString(options.maxCopyRatio)),
            format!("--point_size_copy_ratio={}", double::toString(options.pointSizeCopyRatio)),
            format!("--point_size_allele_fraction={}", double::toString(options.pointSizeAlleleFraction)),
            format!("--output_file={}", getCanonicalPath(outputFile)?),
        ]);
        executor.exec(options.tmp).map_err(RScriptExecutor::messageOnly)?;
        Ok(())
    }
}
