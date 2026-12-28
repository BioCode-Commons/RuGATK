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
    spark_context_factory::SparkContextFactory,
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

fn nonNullable(name: &str) -> Failure {
    Failure(1, format!("Illegal argument value: Argument '{name}' is not a nullable argument type."))
}

fn percentile(args: &ParsedArguments, name: &str, default: f64, max: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(nonNullable(name));
    }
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

// The parser keeps the original operands separately from expanded file lists.
// Only the display string uses those operands. The panel consumes every sample.
fn appendFileArguments(command: &mut String, args: &ParsedArguments, name: &str) {
    if matches!(name, "input" | "arguments_file")
        && crate::queryname_sam::appendOriginalCollection(command, args, name)
    {
        return;
    }
    for value in args.values(name) {
        if name == ANNOTATED_INTERVALS_FILE_LONG_NAME && value == "null" {
            command.push(' ');
            continue;
        }
        command.push_str(" --");
        command.push_str(name);
        command.push(' ');
        command.push_str(&rupicard_jdk::java::io::file::file_name(value));
    }
}

// Barclay groups supplied values in declaration order before the defaults.
// Preserve the order of repeated inputs and render typed numeric values.
fn getCommandLine(
    args: &ParsedArguments, p: &PanelPreprocessing, rank: i32, chunk: i32, sparkMaster: &str,
) -> String {
    let mut command = "CreateReadCountPanelOfNormals".to_owned();
    let mut defaults = String::new();
    let mut add = |command: &mut String, name: &str, value: &str| {
        let out = if args.has(name) {
            command
        } else {
            &mut defaults
        };
        out.push_str(" --");
        out.push_str(name);
        out.push(' ');
        out.push_str(value);
    };
    for name in ["input", ANNOTATED_INTERVALS_FILE_LONG_NAME, "output"] {
        appendFileArguments(&mut command, args, name);
    }
    add(
        &mut command,
        MINIMUM_INTERVAL_MEDIAN_PERCENTILE_LONG_NAME,
        &double::toString(p.minimumIntervalMedianPercentile),
    );
    add(
        &mut command,
        MAXIMUM_ZEROS_IN_SAMPLE_PERCENTAGE_LONG_NAME,
        &double::toString(p.maximumZerosInSamplePercentage),
    );
    add(
        &mut command,
        MAXIMUM_ZEROS_IN_INTERVAL_PERCENTAGE_LONG_NAME,
        &double::toString(p.maximumZerosInIntervalPercentage),
    );
    add(
        &mut command,
        EXTREME_SAMPLE_MEDIAN_PERCENTILE_LONG_NAME,
        &double::toString(p.extremeSampleMedianPercentile),
    );
    add(&mut command, IMPUTE_ZEROS_LONG_NAME, &p.doImputeZeros.to_string());
    add(
        &mut command,
        EXTREME_OUTLIER_TRUNCATION_PERCENTILE_LONG_NAME,
        &double::toString(p.extremeOutlierTruncationPercentile),
    );
    add(&mut command, NUMBER_OF_EIGENSAMPLES_LONG_NAME, &rank.to_string());
    add(&mut command, MAXIMUM_CHUNK_SIZE, &chunk.to_string());
    add(&mut command, "spark-master", sparkMaster);
    // CommandLineProgram declares tmpDir before its special arguments.
    // Record the original GATKPath operand, not the resolved filesystem path.
    if let Some(tmp) = args.get("tmp-dir") {
        if tmp == "null" {
            // Barclay preserves the separator for a supplied, unset option.
            command.push(' ');
        } else {
            add(&mut command, "tmp-dir", tmp);
        }
    }
    add(&mut command, "help", args.get("help").unwrap_or("false"));
    add(&mut command, "version", args.get("version").unwrap_or("false"));
    appendFileArguments(&mut command, args, "arguments_file");
    for (name, default) in [
        ("showHidden", "false"),
        ("verbosity", "INFO"),
        ("QUIET", "false"),
        ("use-jdk-deflater", "false"),
        ("use-jdk-inflater", "false"),
        ("gcs-max-retries", "20"),
        ("gcs-project-for-requester-pays", ""),
    ] {
        add(&mut command, name, args.get(name).unwrap_or(default));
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
    let inputs = files.iter().map(Path::new).chain(annotations);
    let mut missing = None;
    for file in inputs {
        if file.to_string_lossy().contains("://") {
            return Err(Failure(
                69,
                "Only local read-count and annotation files are supported.".into(),
            ));
        }
        if missing.is_none() && !file.exists() {
            missing = Some(file);
        }
    }
    // Barclay binds the exact token "null" to a null File. Do not treat
    // it as a writable relative filename. An explicit "./null" remains a path.
    if output.as_os_str() == "null" {
        return Err(illegalArgument("Null object is not allowed here."));
    }
    validateOutputFiles(&[output])?;
    // Java's validateInputs(File...) defers absent files to the first read.
    if let Some(file) = missing {
        return Err(user(format!(
            "Couldn't read file {}. Error was: The input file does not exist.",
            std::path::absolute(file).map_err(user)?.display()
        )));
    }
    Ok(())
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

fn runPipeline(args: &ParsedArguments, defaultMaster: &str) -> HtsResult<()> {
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
    if args.get(NUMBER_OF_EIGENSAMPLES_LONG_NAME) == Some("null") {
        return Err(nonNullable(NUMBER_OF_EIGENSAMPLES_LONG_NAME));
    }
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
    if args.get(MAXIMUM_CHUNK_SIZE) == Some("null") {
        return Err(nonNullable(MAXIMUM_CHUNK_SIZE));
    }
    let chunk = integer(args, MAXIMUM_CHUNK_SIZE, limit / 16)?;
    if !(1..=limit).contains(&chunk) {
        return Err(Failure(
            1,
            format!(
                "Argument maximum-chunk-size has a bad value: {chunk}. allowed range [1, {limit}]."
            ),
        ));
    }
    // Java binds the numeric arguments before instanceMainPostParseArgs.
    crate::command_line_program_native::checkTempDir(
        args.get("tmp-dir").filter(|&value| value != "null"),
    )?;
    let sparkMaster = if let Some(master) = args.get("spark-master") {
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
        master
    } else {
        defaultMaster
    };
    let files = args.values("input");
    let annotations = args.get(ANNOTATED_INTERVALS_FILE_LONG_NAME)
        .filter(|&value| value != "null")
        .map(Path::new);
    let output = Path::new(args.get("output").ok_or("Missing output")?);
    // This warning concerns the original file count, before filtering or SVD.
    if rank as usize > files.len() && crate::command_line_program_native::warnEnabled() {
        eprintln!("WARN  CreateReadCountPanelOfNormals - Number of eigensamples ({rank}) is greater than the number of input samples ({}); the number of samples retained after filtering will be used instead.", files.len());
    }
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
        &getCommandLine(args, &params, rank, chunk, sparkMaster),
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
    let defaultMaster = SparkContextFactory::determineDefaultSparkMaster()?;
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
    crate::command_line_program_native::withVerbosity(parsed.get("verbosity"), || {
        runPipeline(&parsed, &defaultMaster)
    })
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
