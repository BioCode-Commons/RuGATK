//! DenoiseReadCounts.java, local single-sample standardization and optional panel denoising.
#![allow(non_snake_case)]
use crate::{
    annotated_interval_collection::AnnotatedIntervalCollection,
    annotation_map::AnnotationValue,
    copy_number_annotations::GC_CONTENT,
    copy_number_argument_validation_utils::{illegalArgument, integer, validateOutputFiles},
    copy_number_standard_argument::{
        ANNOTATED_INTERVALS_FILE_LONG_NAME, COUNT_PANEL_OF_NORMALS_FILE_LONG_NAME,
        DENOISED_COPY_RATIOS_FILE_LONG_NAME, NUMBER_OF_EIGENSAMPLES_LONG_NAME,
        STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME,
    },
    failure::{Failure, HtsResult},
    hdf5_svd_read_count_panel_of_normals::HDF5SVDReadCountPanelOfNormals,
    locatable_metadata::LocatableMetadata,
    simple_count_collection::SimpleCountCollection,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    svd_denoised_copy_ratio_result::SVDDenoisedCopyRatioResult,
    svd_denoising_utils::preprocessAndStandardizeSample,
    svd_read_count_panel_of_normals::SVDReadCountPanelOfNormals,
    variant_walker::native::{report, user},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    Spec::new(COUNT_PANEL_OF_NORMALS_FILE_LONG_NAME, "", false, false),
    Spec::new(ANNOTATED_INTERVALS_FILE_LONG_NAME, "", false, false),
    Spec::new(STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME, "", false, false).required(),
    Spec::new(DENOISED_COPY_RATIOS_FILE_LONG_NAME, "", false, false).required(),
    Spec::new(NUMBER_OF_EIGENSAMPLES_LONG_NAME, "", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

fn validateArguments(
    input: &Path,
    annotations: Option<&Path>,
    standardized: &Path,
) -> HtsResult<()> {
    for file in std::iter::once(input).chain(annotations) {
        if file.to_string_lossy().contains("://") {
            return Err(Failure(
                69,
                "Only local count and annotation files are supported.".into(),
            ));
        }
        if !file.exists() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: The input file does not exist.",
                std::path::absolute(file).map_err(user)?.display()
            )));
        }
    }
    // GATK 4.7.0.0 validates only the standardized destination in advance.
    // A failure writing the second file must leave the first file in place.
    validateOutputFiles(&[standardized])
}

pub(crate) fn validateAnnotatedIntervals(
    input: &Path,
    counts: &SimpleCountCollection,
) -> HtsResult<Vec<f64>> {
    let annotations = AnnotatedIntervalCollection::fromFile(input)?;
    if !annotations
        .getRecords()
        .iter()
        .map(|r| r.getInterval())
        .eq(counts.getIntervals())
    {
        return Err(illegalArgument(
            "Annotated intervals do not match provided intervals.",
        ));
    }
    annotations
        .getRecords()
        .iter()
        .map(|r| {
            let AnnotationValue::Double(value) = r.getAnnotationMap().getValue(GC_CONTENT)? else {
                return Err(illegalArgument("Invalid GC_CONTENT annotation type."));
            };
            Ok(*value)
        })
        .collect()
}

fn doWork(args: &ParsedArguments) -> HtsResult<()> {
    let input = Path::new(args.get("input").ok_or("Missing input")?);
    let annotations = args.get(ANNOTATED_INTERVALS_FILE_LONG_NAME).map(Path::new);
    let standardized = Path::new(
        args.get(STANDARDIZED_COPY_RATIOS_FILE_LONG_NAME)
            .ok_or("Missing standardized output")?,
    );
    let denoised = Path::new(
        args.get(DENOISED_COPY_RATIOS_FILE_LONG_NAME)
            .ok_or("Missing denoised output")?,
    );
    let requested = integer(args, NUMBER_OF_EIGENSAMPLES_LONG_NAME, 0)?;
    if requested < 0 {
        return Err(Failure(1,format!("Argument number-of-eigensamples has a bad value: {requested}. minimum allowed value 0")));
    }
    let panel = args
        .get(COUNT_PANEL_OF_NORMALS_FILE_LONG_NAME)
        .map(Path::new);
    validateArguments(
        input,
        if panel.is_some() { None } else { annotations },
        standardized,
    )?;
    let readCounts = SimpleCountCollection::read(input)?;
    if let Some(path) = panel {
        let panel = HDF5SVDReadCountPanelOfNormals::read(path)?;
        let available = panel.getNumEigensamples()?;
        let k = if args.has(NUMBER_OF_EIGENSAMPLES_LONG_NAME) {
            available.min(requested as usize)
        } else {
            available
        };
        return panel.denoise(&readCounts, k)?.write(standardized, denoised);
    }
    let intervalGCContent = annotations
        .map(|file| validateAnnotatedIntervals(file, &readCounts))
        .transpose()?;
    let values = readCounts
        .getRecords()
        .iter()
        .map(|record| f64::from(record.getCount()))
        .collect::<Vec<_>>();
    let standardizedCopyRatioValues =
        preprocessAndStandardizeSample(&values, intervalGCContent.as_deref())?;
    let metadata = SimpleSampleLocatableMetadata::fromParts(
        readCounts.getSampleMetadata().clone(),
        readCounts.getMetadata().getSequenceDictionary().clone(),
    );
    let intervals = readCounts.getIntervals().collect::<Vec<_>>();
    let result = SVDDenoisedCopyRatioResult::new(
        metadata,
        &intervals,
        &standardizedCopyRatioValues,
        &standardizedCopyRatioValues,
    )?;
    result.write(standardized, denoised)
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|v| {
            v.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    doWork(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
