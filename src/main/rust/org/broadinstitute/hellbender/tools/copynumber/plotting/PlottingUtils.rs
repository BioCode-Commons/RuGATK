//! Shared validation and ordered R script arguments for copy-number plots.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{
        illegalArgument, validateAndPrepareOutputDirectories, validateInputs,
    },
    copy_number_standard_argument::OUTPUT_PREFIX_LONG_NAME,
    failure::{Failure, HtsResult},
    model_segments::{count, real},
    r_script_executor::RScriptExecutor,
    reference_utils_native::loadFastaDictionaryFile,
    simple_interval::Locatable,
    variant_walker::native::report,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsStr, path::Path, process::ExitCode};

const CNV_PLOTTING_R_LIBRARY: &str = "CNVPlottingLibrary.R";
const CONTIG_DELIMITER: &str = "CONTIG_DELIMITER";
const MINIMUM_CONTIG_LENGTH_LONG_NAME: &str = "minimum-contig-length";
const MAXIMUM_COPY_RATIO_LONG_NAME: &str = "maximum-copy-ratio";
const POINT_SIZE_COPY_RATIO_LONG_NAME: &str = "point-size-copy-ratio";
pub(crate) const POINT_SIZE_ALLELE_FRACTION_LONG_NAME: &str = "point-size-allele-fraction";
const DEFAULT_MINIMUM_CONTIG_LENGTH: i32 = 1_000_000;
const DEFAULT_MAXIMUM_COPY_RATIO: f64 = 4.0;
const DEFAULT_POINT_SIZE_COPY_RATIO: f64 = 0.2;
const DEFAULT_POINT_SIZE_ALLELE_FRACTION: f64 = 0.4;

const FIELDS: &[Spec<'static>] = &[
    Spec::new("sequence-dictionary", "", false, false).required(),
    Spec::new(MINIMUM_CONTIG_LENGTH_LONG_NAME, "", false, false),
    Spec::new(MAXIMUM_COPY_RATIO_LONG_NAME, "", false, false),
    Spec::new(POINT_SIZE_COPY_RATIO_LONG_NAME, "", false, false),
    Spec::new(OUTPUT_PREFIX_LONG_NAME, "", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

pub(crate) fn run(
    raw: &[impl AsRef<OsStr>],
    toolFields: &[Spec<'static>],
    doWork: fn(&ParsedArguments, &PlotOptions) -> HtsResult<()>,
) -> ExitCode {
    report((|| {
        let words = raw.iter().map(|v| {
            v.as_ref().to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument")
        }).collect::<Result<Vec<_>, _>>()?;
        let fields = [toolFields, FIELDS].concat();
        let args = CommandLineArgumentParser::new(&fields).parseArguments(&words)
            .map_err(|e| Failure(1, e.message))?;
        let options = PlotOptions::new(&args)?;
        crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
        RScriptExecutor::checkIfRunningInGatkLiteDocker()?;
        doWork(&args, &options)
    })())
}

pub(crate) struct PlotOptions<'a> {
    inputSequenceDictionaryFile: &'a str,
    minContigLength: i32,
    pub maxCopyRatio: f64,
    pub pointSizeCopyRatio: f64,
    pub pointSizeAlleleFraction: f64,
    pub outputPrefix: &'a str,
    pub outputDir: &'a Path,
    pub tmp: Option<&'a Path>,
    warn: bool,
}

impl<'a> PlotOptions<'a> {
    fn new(args: &'a ParsedArguments) -> HtsResult<Self> {
        let nonnegative = |key: &str, default| real(args, key, default, 0.0, f64::INFINITY);
        Ok(Self {
            inputSequenceDictionaryFile: args.get("sequence-dictionary").ok_or("Missing sequence dictionary")?,
            minContigLength: count(args, MINIMUM_CONTIG_LENGTH_LONG_NAME, DEFAULT_MINIMUM_CONTIG_LENGTH, 0)?,
            maxCopyRatio: nonnegative(MAXIMUM_COPY_RATIO_LONG_NAME, DEFAULT_MAXIMUM_COPY_RATIO)?,
            pointSizeCopyRatio: nonnegative(POINT_SIZE_COPY_RATIO_LONG_NAME, DEFAULT_POINT_SIZE_COPY_RATIO)?,
            pointSizeAlleleFraction: nonnegative(POINT_SIZE_ALLELE_FRACTION_LONG_NAME, DEFAULT_POINT_SIZE_ALLELE_FRACTION)?,
            outputPrefix: args.get(OUTPUT_PREFIX_LONG_NAME).ok_or("Missing output prefix")?,
            outputDir: Path::new(args.get("output").ok_or("Missing output directory")?),
            tmp: args.get("tmp-dir").map(Path::new),
            warn: !matches!(args.get("verbosity"), Some("ERROR" | "FATAL" | "OFF")),
        })
    }

    pub fn validateArguments(&self, inputs: &[Option<&str>]) -> HtsResult<()> {
        validateInputs(inputs.iter().copied().flatten().chain([self.inputSequenceDictionaryFile]))?;
        if self.outputPrefix.is_empty() {
            return Err(illegalArgument("The string is empty: string must not be null or empty"));
        }
        if self.outputDir.to_string_lossy().contains("://") {
            return Err(Failure(69, "Copy-number plots require a local output directory.".into()));
        }
        validateAndPrepareOutputDirectories(&[self.outputDir])
    }

    pub fn getContigLengthMap(&self, sequenceDictionary: &SAMSequenceDictionary) -> HtsResult<Contigs> {
        let dictionary = loadFastaDictionaryFile(Path::new(self.inputSequenceDictionaryFile))?;
        // PlottingUtils.validateSequenceDictionarySubset in 4.7.0.0 derives
        // *both* sets from sequenceDictionary, not from the plotting dictionary.
        // Both Rust references are non-null. The resulting self-subset test is
        // true by construction. Do not reject differently ordered or missing contigs.
        let _ = sequenceDictionary;
        getContigLengthMap(&dictionary, self.minContigLength, self.warn)
    }
}

pub(crate) struct Contigs {
    pub namesArg: String,
    pub lengthsArg: String,
    lengths: HashMap<String, i32>,
    warn: bool,
}

fn getContigLengthMap(
    dictionary: &SAMSequenceDictionary, minContigLength: i32, warn: bool,
) -> HtsResult<Contigs> {
    if minContigLength < 0 {
        return Err(illegalArgument("Minimum contig length must be non-negative."));
    }
    let mut lengths = HashMap::new();
    let (mut namesArg, mut lengthsArg) = (String::new(), String::new());
    for seq in dictionary.getSequences() {
        let name = seq.getSequenceName().ok_or("Null contig name")?;
        if name.contains(CONTIG_DELIMITER) {
            return Err(illegalArgument(format!("Contig names cannot contain \"{CONTIG_DELIMITER}\".")));
        }
        let length = seq.getSequenceLength();
        if length < minContigLength { continue; }
        if let Some(previous) = lengths.insert(name.to_string(), length) {
            return Err(illegalArgument(format!("Duplicate contig in sequence dictionary: {previous}")));
        }
        if lengths.len() > 1 {
            namesArg.push_str(CONTIG_DELIMITER);
            lengthsArg.push_str(CONTIG_DELIMITER);
        }
        namesArg.push_str(name);
        lengthsArg.push_str(&length.to_string());
    }
    if lengths.is_empty() {
        return Err(illegalArgument("There must be at least one contig above the threshold length in the sequence dictionary."));
    }
    Ok(Contigs { namesArg, lengthsArg, lengths, warn })
}

impl Contigs {
    pub fn validateContigs<T: Locatable>(&self, records: &[T], file: &str) -> HtsResult<()> {
        let mut missing = false;
        let mut exceeds = false;
        for record in records {
            match record.getContig().and_then(|name| self.lengths.get(name)) {
                Some(length) => exceeds |= record.getEnd() > *length,
                None => missing = true,
            }
        }
        if missing && self.warn {
            eprintln!("Contigs present in the file {file} are missing from the sequence dictionary and will not be plotted.");
        }
        if exceeds {
            return Err(illegalArgument(format!("Position present in the file {file} exceeds contig length in the sequence dictionary.")));
        }
        Ok(())
    }
}

pub(crate) fn executor() -> RScriptExecutor {
    let mut executor = RScriptExecutor::new();
    executor.addScript(CNV_PLOTTING_R_LIBRARY, include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/plotting/CNVPlottingLibrary.R"
    )));
    executor
}
