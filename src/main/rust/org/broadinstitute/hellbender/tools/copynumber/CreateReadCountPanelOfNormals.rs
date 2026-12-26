//! CreateReadCountPanelOfNormals.java, local TSV/HDF5 input and version 7 panels.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{illegalArgument, integer, validateOutputFiles},
    copy_number_standard_argument::{
        ANNOTATED_INTERVALS_FILE_LONG_NAME, NUMBER_OF_EIGENSAMPLES_LONG_NAME,
    },
    denoise_read_counts::validateAnnotatedIntervals,
    failure::{Failure, HtsResult},
    hdf5_svd_read_count_panel_of_normals::HDF5SVDReadCountPanelOfNormals,
    hdf5_utils::MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX,
    locatable_metadata::LocatableMetadata,
    simple_count_collection::SimpleCountCollection,
    svd_denoising_utils::PanelPreprocessing,
    variant_walker::native::{report, user},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{collections::HashSet, ffi::OsStr, path::Path, process::ExitCode};

pub const MINIMUM_INTERVAL_MEDIAN_PERCENTILE_LONG_NAME: &str = "minimum-interval-median-percentile";
pub const MAXIMUM_ZEROS_IN_SAMPLE_PERCENTAGE_LONG_NAME: &str = "maximum-zeros-in-sample-percentage";
pub const MAXIMUM_ZEROS_IN_INTERVAL_PERCENTAGE_LONG_NAME: &str =
    "maximum-zeros-in-interval-percentage";
pub const EXTREME_SAMPLE_MEDIAN_PERCENTILE_LONG_NAME: &str = "extreme-sample-median-percentile";
pub const IMPUTE_ZEROS_LONG_NAME: &str = "do-impute-zeros";
pub const EXTREME_OUTLIER_TRUNCATION_PERCENTILE_LONG_NAME: &str =
    "extreme-outlier-truncation-percentile";
pub const MAXIMUM_CHUNK_SIZE: &str = "maximum-chunk-size";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required(),
    Spec::new(ANNOTATED_INTERVALS_FILE_LONG_NAME, "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new(
        MINIMUM_INTERVAL_MEDIAN_PERCENTILE_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        MAXIMUM_ZEROS_IN_SAMPLE_PERCENTAGE_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        MAXIMUM_ZEROS_IN_INTERVAL_PERCENTAGE_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(EXTREME_SAMPLE_MEDIAN_PERCENTILE_LONG_NAME, "", false, false),
    Spec::new(IMPUTE_ZEROS_LONG_NAME, "", true, false),
    Spec::new(
        EXTREME_OUTLIER_TRUNCATION_PERCENTILE_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(NUMBER_OF_EIGENSAMPLES_LONG_NAME, "", false, false),
    Spec::new(MAXIMUM_CHUNK_SIZE, "", false, false),
    Spec::new("spark-master", "", false, false),
    Spec::new("verbosity", "", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
];

fn percentile(args: &ParsedArguments, name: &str, default: f64, max: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    let v = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1,format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
    if v < 0. || v > max {
        return Err(Failure(
            1,
            format!(
                "Argument {name} has a bad value: {}. allowed range [0.0, {}].",
                double::toString(v),
                double::toString(max)
            ),
        ));
    }
    Ok(v)
}

// Barclay groups supplied values in declaration order before the defaults.
// Preserve the order of repeated inputs and render typed numeric values.
fn getCommandLine(args: &ParsedArguments, p: &PanelPreprocessing, rank: i32, chunk: i32) -> String {
    let mut command = "CreateReadCountPanelOfNormals".to_owned();
    let mut defaults = String::new();
    let mut add = |name: &str, value: &str| {
        let out = if args.has(name) {
            &mut command
        } else {
            &mut defaults
        };
        out.push_str(" --");
        out.push_str(name);
        out.push(' ');
        out.push_str(value);
    };
    for name in ["input", ANNOTATED_INTERVALS_FILE_LONG_NAME, "output"] {
        for value in args.values(name) {
            add(name, value);
        }
    }
    add(
        MINIMUM_INTERVAL_MEDIAN_PERCENTILE_LONG_NAME,
        &double::toString(p.minimumIntervalMedianPercentile),
    );
    add(
        MAXIMUM_ZEROS_IN_SAMPLE_PERCENTAGE_LONG_NAME,
        &double::toString(p.maximumZerosInSamplePercentage),
    );
    add(
        MAXIMUM_ZEROS_IN_INTERVAL_PERCENTAGE_LONG_NAME,
        &double::toString(p.maximumZerosInIntervalPercentage),
    );
    add(
        EXTREME_SAMPLE_MEDIAN_PERCENTILE_LONG_NAME,
        &double::toString(p.extremeSampleMedianPercentile),
    );
    add(IMPUTE_ZEROS_LONG_NAME, &p.doImputeZeros.to_string());
    add(
        EXTREME_OUTLIER_TRUNCATION_PERCENTILE_LONG_NAME,
        &double::toString(p.extremeOutlierTruncationPercentile),
    );
    add(NUMBER_OF_EIGENSAMPLES_LONG_NAME, &rank.to_string());
    add(MAXIMUM_CHUNK_SIZE, &chunk.to_string());
    for (name, default) in [
        ("spark-master", "local[*]"),
        ("help", "false"),
        ("version", "false"),
        ("showHidden", "false"),
        ("verbosity", "INFO"),
        ("QUIET", "false"),
        ("use-jdk-deflater", "false"),
        ("use-jdk-inflater", "false"),
        ("gcs-max-retries", "20"),
        ("gcs-project-for-requester-pays", ""),
    ] {
        add(name, args.get(name).unwrap_or(default));
    }
    command.push_str(&defaults);
    command
}

fn validateArguments(files: &[String], annotations: Option<&Path>, output: &Path) -> HtsResult<()> {
    if files.is_empty() {
        return Err(Failure(1, "Argument 'input' is required.".into()));
    }
    if files.iter().collect::<HashSet<_>>().len() != files.len() {
        return Err(illegalArgument(
            "List of input read-counts files cannot contain duplicates.",
        ));
    }
    for file in files.iter().map(Path::new).chain(annotations) {
        if file.to_string_lossy().contains("://") {
            return Err(Failure(
                69,
                "Only local read-count and annotation files are supported.".into(),
            ));
        }
        if !file.exists() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: The input file does not exist.",
                std::path::absolute(file).map_err(user)?.display()
            )));
        }
    }
    validateOutputFiles(&[output])
}

fn constructReadCountMatrix(
    files: &[String],
    first: &SimpleCountCollection,
) -> HtsResult<Vec<Vec<f64>>> {
    let counts = |table: &SimpleCountCollection| {
        table
            .getRecords()
            .iter()
            .map(|r| f64::from(r.getCount()))
            .collect()
    };
    let mut rows = Vec::with_capacity(files.len());
    rows.push(counts(first));
    for filename in &files[1..] {
        let sample = SimpleCountCollection::read(Path::new(filename))?;
        if !sample.getIntervals().eq(first.getIntervals()) {
            return Err(illegalArgument(format!(
                "Intervals for read-counts file {filename} do not match those in other read-counts files.")));
        }
        rows.push(counts(&sample));
    }
    Ok(rows)
}

fn runPipeline(args: &ParsedArguments) -> HtsResult<()> {
    let params = PanelPreprocessing {
        minimumIntervalMedianPercentile: percentile(
            args,
            MINIMUM_INTERVAL_MEDIAN_PERCENTILE_LONG_NAME,
            10.,
            100.,
        )?,
        maximumZerosInSamplePercentage: percentile(
            args,
            MAXIMUM_ZEROS_IN_SAMPLE_PERCENTAGE_LONG_NAME,
            5.,
            100.,
        )?,
        maximumZerosInIntervalPercentage: percentile(
            args,
            MAXIMUM_ZEROS_IN_INTERVAL_PERCENTAGE_LONG_NAME,
            5.,
            100.,
        )?,
        extremeSampleMedianPercentile: percentile(
            args,
            EXTREME_SAMPLE_MEDIAN_PERCENTILE_LONG_NAME,
            2.5,
            50.,
        )?,
        doImputeZeros: args.get(IMPUTE_ZEROS_LONG_NAME).unwrap_or("true") == "true",
        extremeOutlierTruncationPercentile: percentile(
            args,
            EXTREME_OUTLIER_TRUNCATION_PERCENTILE_LONG_NAME,
            0.1,
            50.,
        )?,
    };
    let rank = integer(args, NUMBER_OF_EIGENSAMPLES_LONG_NAME, 20)?;
    if rank < 0 {
        return Err(Failure(
            1,
            format!(
                "Argument number-of-eigensamples has a bad value: {rank}. minimum allowed value 0"
            ),
        ));
    }
    let limit = MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX as i32;
    let chunk = integer(args, MAXIMUM_CHUNK_SIZE, limit / 16)?;
    if !(1..=limit).contains(&chunk) {
        return Err(Failure(
            1,
            format!(
                "Argument maximum-chunk-size has a bad value: {chunk}. allowed range [1, {limit}]."
            ),
        ));
    }
    if let Some(master) = args.get("spark-master") {
        if master != "local"
            && master != "local[*]"
            && !master
                .strip_prefix("local[")
                .and_then(|s| s.strip_suffix(']'))
                .and_then(|s| s.parse::<u32>().ok())
                .is_some_and(|n| n > 0)
        {
            return Err(Failure(
                69,
                "Only local Spark execution is supported.".into(),
            ));
        }
    }
    let files = args.values("input");
    let annotations = args.get(ANNOTATED_INTERVALS_FILE_LONG_NAME).map(Path::new);
    let output = Path::new(args.get("output").ok_or("Missing output")?);
    validateArguments(files, annotations, output)?;
    let cwd = std::env::current_dir().map_err(user)?;
    let sampleFilenames = files
        .iter()
        .map(|path| cwd.join(path).to_string_lossy().into_owned())
        .collect::<Vec<_>>();
    let first = SimpleCountCollection::read(Path::new(&files[0]))?;
    let sequenceDictionary = first.getMetadata().getSequenceDictionary();
    let intervals = first.getIntervals().collect::<Vec<_>>();
    if intervals.len() > chunk as usize {
        return Err(illegalArgument(format!(
            "The number of intervals ({}) in each read-counts file cannot exceed the maximum chunk size ({chunk}).",intervals.len())));
    }
    let gc = annotations
        .map(|path| validateAnnotatedIntervals(path, &first))
        .transpose()?;
    let mut originalReadCounts = constructReadCountMatrix(files, &first)?;
    HDF5SVDReadCountPanelOfNormals::create(
        output,
        &getCommandLine(args, &params, rank, chunk),
        sequenceDictionary,
        &mut originalReadCounts,
        &sampleFilenames,
        &intervals,
        gc.as_deref(),
        &params,
        rank as usize,
        chunk as usize,
    )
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
    runPipeline(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
