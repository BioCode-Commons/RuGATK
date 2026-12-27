//! DetermineGermlineContigPloidy. Local counts and the bundled gcnvkernel entry points.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_sample_metadata::SampleMetadata,
    coverage_per_contig::CoveragePerContig,
    coverage_per_contig_collection::CoveragePerContigCollection,
    failure::HtsResult,
    gatk_tool_native::sequences,
    locatable_metadata::LocatableMetadata,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    variant_walker::native::user,
};
use std::{
    collections::{HashMap, HashSet},
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RunMode {
    COHORT,
    CASE,
}

pub const INPUT_MODEL_INTERVAL_FILE: &str = "interval_list.tsv";
pub const CONTIG_PLOIDY_PRIORS_FILE_LONG_NAME: &str = "contig-ploidy-priors";

pub struct DetermineGermlineContigPloidy {
    inputReadCountPaths: Vec<PathBuf>,
    specifiedIntervals: SimpleIntervalCollection,
}

impl DetermineGermlineContigPloidy {
    pub fn new(
        inputReadCountPaths: Vec<PathBuf>,
        specifiedIntervals: SimpleIntervalCollection,
    ) -> HtsResult<Self> {
        if inputReadCountPaths.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        if inputReadCountPaths.iter().collect::<HashSet<_>>().len() != inputReadCountPaths.len() {
            return Err(illegalArgument(
                "List of input read-count files cannot contain duplicates.",
            ));
        }
        Ok(Self {
            inputReadCountPaths,
            specifiedIntervals,
        })
    }

    /// Explicit intervals have already been resolved against the first sample's dictionary.
    pub fn setModeAndResolveIntervals(
        paths: Vec<PathBuf>,
        inputModelDir: Option<&Path>,
        priors: Option<&Path>,
        intervals: Option<Vec<SimpleInterval>>,
    ) -> HtsResult<(RunMode, Self)> {
        let (mode, tool, _) = Self::resolveInputs(paths, inputModelDir, priors, intervals, None)?;
        Ok((mode, tool))
    }

    fn resolveInputs(
        paths: Vec<PathBuf>,
        inputModelDir: Option<&Path>,
        priors: Option<&Path>,
        intervals: Option<Vec<SimpleInterval>>,
        args: Option<&ParsedArguments>,
    ) -> HtsResult<(RunMode, Self, Option<SimpleCountCollection>)> {
        let (mode, specified, first) = if let Some(model) = inputModelDir {
            if priors.is_some() {
                return Err(user("Bad input: Invalid combination of inputs: Running in case mode, but contig-ploidy priors were provided."));
            }
            if intervals.is_some()
                || args.is_some_and(|a| a.has("intervals") || a.has("exclude-intervals"))
            {
                return Err(user("Bad input: Invalid combination of inputs: Running in CASE mode, but intervals were provided."));
            }
            let file = model.join(INPUT_MODEL_INTERVAL_FILE);
            if !file.exists() {
                let abs = std::env::current_dir().map_err(user)?.join(file);
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The input file does not exist.",
                    abs.display()
                )));
            }
            (
                RunMode::CASE,
                SimpleIntervalCollection::fromFile(&file)?,
                None,
            )
        } else {
            if paths.len() < 2 {
                return Err(illegalArgument(
                    "At least two samples must be provided in COHORT mode.",
                ));
            }
            if priors.is_none() {
                return Err(user(
                    "Bad input: Contig-ploidy priors must be provided in cohort mode.",
                ));
            }
            let (first, intervals) =
                crate::copy_number_argument_validation_utils::resolveIntervals(
                    &paths[0], args, intervals,
                )?;
            (
                RunMode::COHORT,
                SimpleIntervalCollection::new(first.getMetadata(), intervals)?,
                Some(first),
            )
        };
        Ok((mode, Self::new(paths, specified)?, first))
    }

    pub fn getSpecifiedIntervals(&self) -> &SimpleIntervalCollection {
        &self.specifiedIntervals
    }

    pub fn writeSamplesByCoveragePerContig(&self, file: &Path) -> HtsResult<()> {
        self.writeCoverage(file, None)
    }
    fn writeCoverage(
        &self,
        file: &Path,
        mut first: Option<SimpleCountCollection>,
    ) -> HtsResult<()> {
        let metadata = self.specifiedIntervals.getMetadata();
        let master = sequences(metadata.getSequenceDictionary())?;
        let mut contigs = Vec::new();
        let mut distinct = HashSet::new();
        let mut subset = HashSet::with_capacity(self.specifiedIntervals.size());
        for interval in self.specifiedIntervals.getRecords() {
            if distinct.insert(interval.getContig()) {
                contigs.push(interval.getContig().to_owned());
            }
            subset.insert(interval.clone());
        }

        let mut rows = Vec::with_capacity(self.inputReadCountPaths.len());
        for path in &self.inputReadCountPaths {
            let counts = if let Some(mut loaded) = first.take() {
                loaded.retainIntervals(&subset);
                loaded
            } else {
                SimpleCountCollection::readAndSubset(path, Some(&subset))?
            };
            let current = sequences(counts.getMetadata().getSequenceDictionary())?;
            if compareDictionaries(&current, &master, true)
                != SequenceDictionaryCompatibility::IDENTICAL
            {
                eprintln!("WARN  DetermineGermlineContigPloidy - Sequence dictionary for read-count file {} does not match that in other read-count files.", path.display());
            }
            if counts.getRecords().len() != subset.len() {
                return Err(illegalArgument(format!(
                    "Intervals for read-count file {} do not contain all specified intervals.",
                    path.display()
                )));
            }
            let mut totals: HashMap<String, i32> = HashMap::with_capacity(contigs.len());
            for count in counts.getRecords() {
                // Java Collectors.summingInt wraps at signed 32-bit bounds.
                if let Some(total) = totals.get_mut(count.getContig()) {
                    *total = total.wrapping_add(count.getCount());
                } else {
                    totals.insert(count.getContig().to_owned(), count.getCount());
                }
            }
            rows.push(CoveragePerContig::new(
                counts.getSampleMetadata().getSampleName(),
                totals,
            )?);
        }
        CoveragePerContigCollection::new(metadata, rows, contigs)?.write(file)
    }
}

use crate::{
    copy_number_argument_validation_utils::{
        getCanonicalOutputPath, getCanonicalPath, validateAndPrepareOutputDirectories,
        validateInputs, withGermlineScript,
    },
    germline_contig_ploidy_hybrid_advi_argument_collection::GermlineContigPloidyHybridADVIArgumentCollection,
    germline_contig_ploidy_model_argument_collection::GermlineContigPloidyModelArgumentCollection,
    hybrid_advi_argument_collection::{argumentDouble, instanceMain, HybridADVIArgumentCollection},
    python_script_executor::PythonScriptExecutor,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub const COHORT_DETERMINE_PLOIDY_AND_DEPTH_PYTHON_SCRIPT: &str =
    "cohort_determine_ploidy_and_depth.py";
pub const CASE_DETERMINE_PLOIDY_AND_DEPTH_PYTHON_SCRIPT: &str =
    "case_determine_ploidy_and_depth.py";
pub const MODEL_PATH_SUFFIX: &str = "-model";
pub const CALLS_PATH_SUFFIX: &str = "-calls";

struct PloidyArguments<'a> {
    model: GermlineContigPloidyModelArgumentCollection,
    hybrid: GermlineContigPloidyHybridADVIArgumentCollection,
    inputModelDir: Option<&'a Path>,
    priors: Option<&'a Path>,
    outputDir: &'a Path,
    outputPrefix: &'a str,
}
impl PloidyArguments<'_> {
    fn validateArguments(&self, paths: &[PathBuf]) -> HtsResult<()> {
        self.model.validate()?;
        self.hybrid.validate();
        if paths.iter().collect::<HashSet<_>>().len() != paths.len() {
            return Err(illegalArgument(
                "List of input read-count files cannot contain duplicates.",
            ));
        }
        for f in paths {
            if !f.is_file() && !f.to_string_lossy().contains("://") {
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The input file does not exist.",
                    std::env::current_dir().map_err(user)?.join(f).display()
                )));
            }
        }
        for f in paths
            .iter()
            .map(PathBuf::as_path)
            .chain(self.priors)
            .chain(self.inputModelDir)
        {
            validateInputs([f.to_str().ok_or_else(|| user("Invalid UTF-8 path"))?])?;
        }
        if self.outputPrefix.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty.",
            ));
        }
        validateAndPrepareOutputDirectories(&[self.outputDir])
    }
    fn executeDeterminePloidyAndDepthPythonScript(
        &self,
        mode: RunMode,
        script: &Path,
        coverage: &Path,
        intervals: &Path,
    ) -> HtsResult<()> {
        let output = |suffix: &str| getCanonicalOutputPath(self.outputDir, self.outputPrefix, suffix);
        let mut arguments = vec![
            format!("--sample_coverage_metadata={}", getCanonicalPath(coverage)?),
            format!("--output_calls_path={}", output(CALLS_PATH_SUFFIX)?),
        ];
        arguments.extend(self.model.generatePythonArguments(mode));
        arguments.extend(self.hybrid.generatePythonArguments());
        match mode {
            RunMode::COHORT => {
                arguments.push(format!("--interval_list={}", getCanonicalPath(intervals)?));
                arguments.push(format!(
                    "--contig_ploidy_prior_table={}",
                    getCanonicalPath(self.priors.ok_or("Missing priors")?)?
                ));
                arguments.push(format!(
                    "--output_model_path={}",
                    output(MODEL_PATH_SUFFIX)?
                ));
            }
            RunMode::CASE => arguments.push(format!(
                "--input_model_path={}",
                getCanonicalPath(self.inputModelDir.ok_or("Missing model")?)?
            )),
        }
        if !PythonScriptExecutor::new(true)?.executeScript(
            script.to_str().ok_or("Invalid UTF-8 path")?,
            &[],
            &arguments,
        )? {
            return Err(user("Python return code was non-zero."));
        }
        Ok(())
    }
}

fn doWork(
    args: &ParsedArguments,
    hybrid: GermlineContigPloidyHybridADVIArgumentCollection,
) -> HtsResult<()> {
    let mut model = GermlineContigPloidyModelArgumentCollection::default();
    model.meanBiasStandardDeviation = argumentDouble(
        args,
        "mean-bias-standard-deviation",
        model.meanBiasStandardDeviation,
    )?;
    model.globalPsiScale = argumentDouble(args, "global-psi-scale", model.globalPsiScale)?;
    model.mappingErrorRate = argumentDouble(args, "mapping-error-rate", model.mappingErrorRate)?;
    model.samplePsiScale = argumentDouble(args, "sample-psi-scale", model.samplePsiScale)?;
    let options = PloidyArguments {
        model,
        hybrid,
        inputModelDir: args.get("model").map(Path::new),
        priors: args.get(CONTIG_PLOIDY_PRIORS_FILE_LONG_NAME).map(Path::new),
        outputDir: Path::new(args.get("output").ok_or("Missing output")?),
        outputPrefix: args.get("output-prefix").ok_or("Missing output prefix")?,
    };
    crate::germline_cnv_caller::checkEnvironment()?;
    let paths = args
        .values("input")
        .iter()
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    options.validateArguments(&paths)?;
    let (mode, tool, first) = DetermineGermlineContigPloidy::resolveInputs(
        paths,
        options.inputModelDir,
        options.priors,
        None,
        Some(args),
    )?;
    let (name,source):(&str,&[u8])=match mode{
        RunMode::COHORT=>(COHORT_DETERMINE_PLOIDY_AND_DEPTH_PYTHON_SCRIPT,include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/cohort_determine_ploidy_and_depth.py"))),
        RunMode::CASE=>(CASE_DETERMINE_PLOIDY_AND_DEPTH_PYTHON_SCRIPT,include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/case_determine_ploidy_and_depth.py"))),
    };
    withGermlineScript(args.get("tmp-dir"), name, source, |scratch| {
        let intervals = scratch.join("intervals.tsv");
        let coverage = scratch.join("samples-by-coverage-per-contig.tsv");
        tool.specifiedIntervals.write(&intervals)?;
        tool.writeCoverage(&coverage, first)?;
        options.executeDeterminePloidyAndDepthPythonScript(
            mode,
            &scratch.join(name),
            &coverage,
            &intervals,
        )
    })
}

pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    const FIELDS: &[Spec<'static>] = &[
        Spec::new(CONTIG_PLOIDY_PRIORS_FILE_LONG_NAME, "", false, false),
        Spec::new("mean-bias-standard-deviation", "", false, false),
        Spec::new("global-psi-scale", "", false, false),
    ];
    crate::variant_walker::native::report(instanceMain(
        args,
        FIELDS,
        crate::main_program::ToolUsage::DETERMINE_GERMLINE_CONTIG_PLOIDY,
        GermlineContigPloidyHybridADVIArgumentCollection::default(),
        doWork,
    ))
}
