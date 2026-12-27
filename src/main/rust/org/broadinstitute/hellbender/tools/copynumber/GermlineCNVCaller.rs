//! GATK 4.7 germline CNV orchestration for local count tables.
//! The caller supplies a private scratch directory and any resolved -L intervals.
#![allow(non_snake_case)]
use crate::{
    annotated_interval_collection::AnnotatedIntervalCollection,
    copy_number_argument_validation_utils::{
        getCanonicalOutputPath, getCanonicalPath, illegalArgument,
        validateAndPrepareOutputDirectories, validateInputs,
    },
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    germline_calling_argument_collection::GermlineCallingArgumentCollection,
    germline_cnv_hybrid_advi_argument_collection::GermlineCNVHybridADVIArgumentCollection,
    germline_denoising_model_argument_collection::GermlineDenoisingModelArgumentCollection,
    hybrid_advi_argument_collection::HybridADVIArgumentCollection,
    locatable_metadata::LocatableMetadata,
    python_script_executor::PythonScriptExecutor,
    script_executor::ScriptExecutor,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    variant_walker::native::user,
};
use rupicard_jdk::java::util::random::Random;
use std::{
    collections::HashSet,
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RunMode {
    COHORT,
    CASE,
}
pub const COHORT_DENOISING_CALLING_PYTHON_SCRIPT: &str = "cohort_denoising_calling.py";
pub const CASE_SAMPLE_CALLING_PYTHON_SCRIPT: &str = "case_denoising_calling.py";
pub const INPUT_MODEL_INTERVAL_FILE: &str = "interval_list.tsv";
pub const MODEL_PATH_SUFFIX: &str = "-model";
pub const CALLS_PATH_SUFFIX: &str = "-calls";
pub const TRACKING_PATH_SUFFIX: &str = "-tracking";
pub const CONTIG_PLOIDY_CALLS_DIRECTORY_LONG_NAME: &str = "contig-ploidy-calls";
pub const RUN_MODE_LONG_NAME: &str = "run-mode";
const STARTING_SEED: i32 = 1984;
const DIVERGED_INFERENCE_EXIT_CODE: i32 = 239;

pub struct GermlineCNVCaller {
    pub inputReadCountPaths: Vec<PathBuf>,
    pub runMode: RunMode,
    pub inputContigPloidyCallsDir: PathBuf,
    pub inputModelDir: Option<PathBuf>,
    pub inputAnnotatedIntervalsFile: Option<PathBuf>,
    pub outputPrefix: String,
    pub outputDir: PathBuf,
    pub germlineCallingArgumentCollection: GermlineCallingArgumentCollection,
    pub germlineDenoisingModelArgumentCollection: GermlineDenoisingModelArgumentCollection,
    pub germlineCNVHybridADVIArgumentCollection: GermlineCNVHybridADVIArgumentCollection,
    /// Names that Barclay marked as explicitly set, even when equal to a default.
    pub explicit: HashSet<String>,
}

pub struct ResolvedInputs {
    pub specifiedIntervals: SimpleIntervalCollection,
    pub specifiedIntervalsFile: PathBuf,
    first: Option<SimpleCountCollection>,
    subset: HashSet<SimpleInterval>,
}
impl GermlineCNVCaller {
    pub fn onStartup(&self) -> HtsResult<()> {
        checkEnvironment()
    }
    pub fn validateArguments(&self) -> HtsResult<()> {
        self.germlineCallingArgumentCollection
            .validate(&self.explicit, self.runMode)?;
        self.germlineDenoisingModelArgumentCollection
            .validate(&self.explicit, self.runMode)?;
        self.germlineCNVHybridADVIArgumentCollection.validate();
        if self.inputReadCountPaths.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let mut seen = HashSet::new();
        if !self
            .inputReadCountPaths
            .iter()
            .all(|p| seen.insert(p.as_os_str()))
        {
            return Err(illegalArgument(
                "List of input read-count file paths cannot contain duplicates.",
            ));
        }
        for f in &self.inputReadCountPaths {
            if !f.is_file() && !f.to_string_lossy().contains("://") {
                let path = std::env::current_dir().map_err(user)?.join(f);
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The input file does not exist.",
                    path.display()
                )));
            }
            validateInputs([f.to_str().ok_or_else(|| user("Invalid UTF-8 path"))?])?;
        }
        for f in [
            Some(&self.inputContigPloidyCallsDir),
            self.inputModelDir.as_ref(),
            self.inputAnnotatedIntervalsFile.as_ref(),
        ]
        .into_iter()
        .flatten()
        {
            validateInputs([f.to_str().ok_or_else(|| user("Invalid UTF-8 path"))?])?;
        }
        if self.outputPrefix.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty.",
            ));
        }
        validateAndPrepareOutputDirectories(&[&self.outputDir])
    }

    pub fn resolveIntervals(
        &self,
        intervals: Option<Vec<SimpleInterval>>,
        scratch: &Path,
    ) -> HtsResult<ResolvedInputs> {
        self.resolveWithArguments(intervals, scratch, None)
    }
    fn resolveWithArguments(
        &self,
        intervals: Option<Vec<SimpleInterval>>,
        scratch: &Path,
        args: Option<&rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments>,
    ) -> HtsResult<ResolvedInputs> {
        let provided = intervals.is_some()
            || args.is_some_and(|a| a.has("intervals") || a.has("exclude-intervals"));
        let (specifiedIntervals, specifiedIntervalsFile, first) = if let Some(dir) =
            &self.inputModelDir
        {
            let file = dir.join(INPUT_MODEL_INTERVAL_FILE);
            (SimpleIntervalCollection::fromFile(&file)?, file, None)
        } else {
            let (first, selected) = crate::copy_number_argument_validation_utils::resolveIntervals(
                &self.inputReadCountPaths[0],
                args,
                intervals,
            )?;
            let specified = SimpleIntervalCollection::new(first.getMetadata(), selected)?;
            (specified, scratch.join("intervals.tsv"), Some(first))
        };
        let subset: HashSet<_> = specifiedIntervals.getRecords().iter().cloned().collect();
        if self.inputModelDir.is_none() {
            if let Some(path) = &self.inputAnnotatedIntervalsFile {
                let annotated = AnnotatedIntervalCollection::fromFile(path)?;
                let metadata = specifiedIntervals.getMetadata();
                if compareDictionaries(
                    &sequences(annotated.getMetadata().getSequenceDictionary())?,
                    &sequences(metadata.getSequenceDictionary())?,
                    true,
                ) != SequenceDictionaryCompatibility::IDENTICAL
                {
                    eprintln!("WARN  GermlineCNVCaller - Sequence dictionary in annotated-intervals file does not match the master sequence dictionary.");
                }
                let records: Vec<_> = annotated
                    .getRecords()
                    .iter()
                    .filter(|x| subset.contains(x.getInterval()))
                    .cloned()
                    .collect();
                if records.len() != subset.len() {
                    return Err(illegalArgument(
                        "Annotated intervals do not contain all specified intervals.",
                    ));
                }
                AnnotatedIntervalCollection::new(metadata.clone(), records)?
                    .write(&specifiedIntervalsFile)?;
            } else {
                specifiedIntervals.write(&specifiedIntervalsFile)?;
            }
        }
        if self.runMode == RunMode::COHORT {
            if self.inputReadCountPaths.len() < 2 {
                return Err(illegalArgument(
                    "At least two samples must be provided in COHORT mode.",
                ));
            }
        } else {
            if self.inputModelDir.is_none() {
                return Err(illegalArgument(
                    "An input denoising-model directory must be provided in CASE mode.",
                ));
            }
            if provided {
                return Err(user("Bad input: Invalid combination of inputs: Running in CASE mode, but intervals were provided."));
            }
            if self.inputAnnotatedIntervalsFile.is_some() {
                return Err(user("Bad input: Invalid combination of inputs: Running in CASE mode,but annotated intervals were provided."));
            }
        }
        Ok(ResolvedInputs {
            specifiedIntervals,
            specifiedIntervalsFile,
            first,
            subset,
        })
    }

    pub fn writeIntervalSubsetReadCountFiles(
        &self,
        inputs: &mut ResolvedInputs,
        scratch: &Path,
    ) -> HtsResult<Vec<PathBuf>> {
        let master = sequences(
            inputs
                .specifiedIntervals
                .getMetadata()
                .getSequenceDictionary(),
        )?;
        let mut files = Vec::with_capacity(self.inputReadCountPaths.len());
        for (i, path) in self.inputReadCountPaths.iter().enumerate() {
            // resolveIntervals already decoded the first local count file.
            let counts = if let Some(mut first) = inputs.first.take() {
                first.retainIntervals(&inputs.subset);
                first
            } else {
                SimpleCountCollection::readAndSubset(path, Some(&inputs.subset))?
            };
            let current = sequences(counts.getMetadata().getSequenceDictionary())?;
            if compareDictionaries(&current, &master, true)
                != SequenceDictionaryCompatibility::IDENTICAL
            {
                eprintln!("WARN  GermlineCNVCaller - Sequence dictionary for read-count file {} does not match that in other read-count files.",path.display());
            }
            if counts.getRecords().len() != inputs.subset.len() {
                return Err(illegalArgument(format!(
                    "Intervals for read-count file {} do not contain all specified intervals.",
                    path.display()
                )));
            }
            let output = scratch.join(format!("sample-{i}.rc.tsv"));
            counts.write(&output)?;
            files.push(output);
        }
        Ok(files)
    }
    pub fn composePythonArguments(
        &self,
        specifiedIntervalsFile: &Path,
        files: &[PathBuf],
        randomSeed: i32,
    ) -> HtsResult<Vec<String>> {
        let path = |suffix: &str| getCanonicalOutputPath(&self.outputDir, &self.outputPrefix, suffix);
        let mut arguments = vec![
            format!(
                "--ploidy_calls_path={}",
                getCanonicalPath(&self.inputContigPloidyCallsDir)?
            ),
            format!("--output_calls_path={}", path(CALLS_PATH_SUFFIX)?),
            format!("--output_tracking_path={}", path(TRACKING_PATH_SUFFIX)?),
        ];
        if let Some(dir) = &self.inputModelDir {
            arguments.push(format!("--input_model_path={}", getCanonicalPath(dir)?));
        }
        arguments.push(format!("--random_seed={randomSeed}"));
        if self.runMode == RunMode::COHORT {
            arguments.extend([
                format!(
                    "--modeling_interval_list={}",
                    getCanonicalPath(specifiedIntervalsFile)?
                ),
                format!("--output_model_path={}", path(MODEL_PATH_SUFFIX)?),
                format!(
                    "--enable_explicit_gc_bias_modeling={}",
                    if self.inputAnnotatedIntervalsFile.is_some() {
                        "True"
                    } else {
                        "False"
                    }
                ),
            ]);
        }
        arguments.push("--read_count_tsv_files".to_owned());
        for f in files {
            arguments.push(getCanonicalPath(f)?);
        }
        arguments.extend(
            self.germlineDenoisingModelArgumentCollection
                .generatePythonArguments(self.runMode),
        );
        arguments.extend(
            self.germlineCallingArgumentCollection
                .generatePythonArguments(self.runMode),
        );
        arguments.extend(
            self.germlineCNVHybridADVIArgumentCollection
                .generatePythonArguments(),
        );
        Ok(arguments)
    }

    /// Retrying a diverged fit draws a single seed from the original JDK stream.
    pub fn doWork(
        &self,
        intervals: Option<Vec<SimpleInterval>>,
        scratch: &Path,
        scripts: &Path,
    ) -> HtsResult<()> {
        self.doWorkWithArguments(intervals, scratch, scripts, None)
    }
    fn doWorkWithArguments(
        &self,
        intervals: Option<Vec<SimpleInterval>>,
        scratch: &Path,
        scripts: &Path,
        args: Option<&rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments>,
    ) -> HtsResult<()> {
        self.validateArguments()?;
        let mut inputs = self.resolveWithArguments(intervals, scratch, args)?;
        let files = self.writeIntervalSubsetReadCountFiles(&mut inputs, scratch)?;
        let script = scripts.join(match self.runMode {
            RunMode::COHORT => COHORT_DENOISING_CALLING_PYTHON_SCRIPT,
            RunMode::CASE => CASE_SAMPLE_CALLING_PYTHON_SCRIPT,
        });
        let script = script.to_str().ok_or_else(|| user("Invalid UTF-8 path"))?;
        let mut executor = PythonScriptExecutor::new(true)?;
        let mut seed = STARTING_SEED;
        loop {
            let args = self.composePythonArguments(&inputs.specifiedIntervalsFile, &files, seed)?;
            let result = executor
                .executeScriptAndGetOutput(script, &[], &args)?
                .ok_or_else(|| Failure(3, "Python process returned no output.".into()))?;
            match result.getExitValue() {
                0 => return Ok(()),
                DIVERGED_INFERENCE_EXIT_CODE if seed == STARTING_SEED => {
                    seed = Random::new(i64::from(STARTING_SEED)).nextInt()
                }
                _ => {
                    return Err(executor
                        .getScriptException(executor.getExceptionMessageFromScriptError(&result)))
                }
            }
        }
    }
}

pub(crate) fn checkEnvironment() -> HtsResult<()> {
    ScriptExecutor::checkIfRunningInGatkLiteDocker(concat!(
        "It appears that you are running the GATK Lite docker image. This is a ",
        "reduced size image which doesn't contain the necessary Python and R ",
        "libraries for some of the tools. If you need to generate plots or run ",
        "tools that are based on Python, please use the full GATK docker image."
    ))?;
    PythonScriptExecutor::checkPythonEnvironmentForPackage("gcnvkernel")
}

fn runCaller(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments,
    hybrid: GermlineCNVHybridADVIArgumentCollection,
) -> HtsResult<()> {
    use crate::{
        copy_number_argument_validation_utils::{integer, withGermlineScript},
        germline_denoising_model_argument_collection::CopyNumberPosteriorExpectationMode as Mode,
        hybrid_advi_argument_collection::{argumentDouble, boundInteger},
        train_variant_annotations_model::badEnum,
    };
    let runMode = match args.get("run-mode").ok_or("Missing run mode")? {
        "COHORT" => RunMode::COHORT,
        "CASE" => RunMode::CASE,
        other => return Err(badEnum("run-mode", other, "RunMode", "COHORT, CASE")),
    };
    let mut calling = GermlineCallingArgumentCollection::default();
    let mut denoising = GermlineDenoisingModelArgumentCollection::default();
    macro_rules! floating {
        ($obj:ident; $($field:ident => $name:literal),* $(,)?)=>{$(
            $obj.$field=argumentDouble(args,$name,$obj.$field)?;
        )*};
    }
    floating!(calling;
        pAlt=>"p-alt",pActive=>"p-active",cnvCoherenceLength=>"cnv-coherence-length",
        classCoherenceLength=>"class-coherence-length");
    calling.maxCopyNumber = boundInteger(args, "max-copy-number", calling.maxCopyNumber, 0)?;
    floating!(denoising;
        mappingErrorRate=>"mapping-error-rate",intervalPsiScale=>"interval-psi-scale",
        samplePsiScale=>"sample-psi-scale",depthCorrectionTau=>"depth-correction-tau",
        logMeanBiasStandardDeviation=>"log-mean-bias-standard-deviation",
        initARDRelUnexplainedVariance=>"init-ard-rel-unexplained-variance",
        gcCurveStandardDeviation=>"gc-curve-standard-deviation");
    denoising.maxBiasFactors = boundInteger(args, "max-bias-factors", denoising.maxBiasFactors, 0)?;
    denoising.numGCBins = boundInteger(args, "num-gc-bins", denoising.numGCBins, 2)?;
    denoising.activeClassPaddingHybridMode = integer(
        args,
        "active-class-padding-hybrid-mode",
        denoising.activeClassPaddingHybridMode,
    )?;
    denoising.numSamplesCopyRatioApprox = integer(
        args,
        "num-samples-copy-ratio-approx",
        denoising.numSamplesCopyRatioApprox,
    )?;
    if let Some(v) = args.get("enable-bias-factors") {
        denoising.enableBiasFactors = v.eq_ignore_ascii_case("true");
    }
    if let Some(v) = args.get("copy-number-posterior-expectation-mode") {
        denoising.copyNumberPosteriorExpectationMode = match v {
            "MAP" => Mode::MAP,
            "EXACT" => Mode::EXACT,
            "HYBRID" => Mode::HYBRID,
            _ => {
                return Err(badEnum(
                    "copy-number-posterior-expectation-mode",
                    v,
                    "CopyNumberPosteriorExpectationMode",
                    "MAP, EXACT, HYBRID",
                ))
            }
        };
    }
    let tool = GermlineCNVCaller {
        runMode,
        inputReadCountPaths: args.values("input").iter().map(PathBuf::from).collect(),
        inputContigPloidyCallsDir: args
            .get("contig-ploidy-calls")
            .ok_or("Missing contig-ploidy calls")?
            .into(),
        inputModelDir: args.get("model").map(PathBuf::from),
        inputAnnotatedIntervalsFile: args.get("annotated-intervals").map(PathBuf::from),
        outputPrefix: args
            .get("output-prefix")
            .ok_or("Missing output prefix")?
            .to_owned(),
        outputDir: args.get("output").ok_or("Missing output")?.into(),
        germlineCallingArgumentCollection: calling,
        germlineDenoisingModelArgumentCollection: denoising,
        germlineCNVHybridADVIArgumentCollection: hybrid,
        explicit: args
            .names()
            .filter(|name| args.has(name))
            .map(str::to_owned)
            .collect(),
    };
    tool.onStartup()?;
    let (script,source):(&str,&[u8])=match runMode{
        RunMode::COHORT=>(COHORT_DENOISING_CALLING_PYTHON_SCRIPT,include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/cohort_denoising_calling.py"))),
        RunMode::CASE=>(CASE_SAMPLE_CALLING_PYTHON_SCRIPT,include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/case_denoising_calling.py"))),
    };
    withGermlineScript(args.get("tmp-dir"), script, source, |scratch| {
        tool.doWorkWithArguments(None, scratch, scratch, Some(args))
    })
}

pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
    const fn option(n: &'static str) -> Spec<'static> {
        Spec::new(n, "", false, false)
    }
    const FIELDS: &[Spec<'static>] = &[
        option(RUN_MODE_LONG_NAME).required(),
        option(CONTIG_PLOIDY_CALLS_DIRECTORY_LONG_NAME).required(),
        option("annotated-intervals"),
        option("p-alt"),
        option("p-active"),
        option("cnv-coherence-length"),
        option("class-coherence-length"),
        option("max-copy-number"),
        option("max-bias-factors"),
        option("interval-psi-scale"),
        option("depth-correction-tau"),
        option("log-mean-bias-standard-deviation"),
        option("init-ard-rel-unexplained-variance"),
        option("num-gc-bins"),
        option("gc-curve-standard-deviation"),
        option("copy-number-posterior-expectation-mode"),
        Spec::new("enable-bias-factors", "", true, false),
        option("active-class-padding-hybrid-mode"),
        option("num-samples-copy-ratio-approx"),
    ];
    crate::variant_walker::native::report(crate::hybrid_advi_argument_collection::instanceMain(
        args,
        FIELDS,
        crate::main_program::ToolUsage::GERMLINE_CNV_CALLER,
        GermlineCNVHybridADVIArgumentCollection::default(),
        runCaller,
    ))
}
