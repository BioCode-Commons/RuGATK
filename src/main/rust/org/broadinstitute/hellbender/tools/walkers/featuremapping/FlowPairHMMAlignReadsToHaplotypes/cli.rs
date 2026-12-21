//! Arguments and ReadWalker lifecycle of FlowPairHMMAlignReadsToHaplotypes.
#![allow(non_snake_case)]

use super::{FlowPairHMMAlignReadsToHaplotypes as Walker, OWNER};
use crate::{
    command_line_program::{
        self as program, ArgumentExceptionSite as At, Cardinality, ParsedArguments,
    },
    flow_based_alignment_argument_collection::FlowBasedAlignmentArgumentCollection,
    gatk_tool::{self, cli::Options, GATKTool},
    haplotype_caller_argument_collection::{addAlignmentArguments, Value},
    java_stack_trace::{self, CallerScope, Site},
    likelihood_engine_argument_collection::{
        LikelihoodEngineArgumentCollection, DRAGEN_PD_PAIR_HMM_IMPLEMENTATION_LONG_NAME,
        FLOW_HMM_ENGINE_FLAT_DELETION_PENATLY_LONG_NAME,
        FLOW_HMM_ENGINE_FLAT_INSERTION_PENATLY_LONG_NAME,
        FLOW_HMM_ENGINE_MIN_INDEL_ADJUST_LONG_NAME,
    },
    read_likelihood_calculation_engine::Implementation,
    reference_types::{Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsString, process::ExitCode};

const TOOL: &str = "FlowPairHMMAlignReadsToHaplotypes";
const READ_WALKER: &str = "org.broadinstitute.hellbender.engine.ReadWalker";

struct Command {
    haplotypesFa: Option<String>,
    refHaplotypeName: Option<String>,
    conciseOutputFormat: bool,
    alignerName: Option<Implementation>,
    fbargs: FlowBasedAlignmentArgumentCollection,
    likelihoodArgs: LikelihoodEngineArgumentCollection,
    pcrModelCleared: bool,
    options: Options,
    config: crate::gatk_config::GATKConfig,
}

fn parse(
    env: &mut JNIEnv,
    args: &[OsString],
    usage: &mut program::ToolUsage,
) -> HtsResult<Option<Command>> {
    use Cardinality::{Bool, Optional, Required};
    let raw = program::platformArguments(env, args)?;
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    // Main.extractCommandLineProgram handles an explicit version request before
    // constructing the tool or discovering its plugins.
    if raw.iter().any(|arg| matches!(arg.as_str(), "-version" | "--version")) {
        crate::main_program::print_version_to_system_out(env)?;
        return Ok(None);
    }
    crate::logging_utils::initialize(env)?;
    crate::read_walker::filter_options::header::checkSingleReadFilterDescriptor(
        env, config.read_filter_packages(),
    )?;
    let discovered = config.discoveredReadFilters();
    usage.configureReadFilters(&config, &discovered);
    let mut fields = vec![
        arg("haplotypes", "H", "GATKPath", Required),
        arg("ref-haplotype", "", "String", Optional),
        // Enforce presence here, separately from Options' non-null output validation.
        arg("output", "O", "String", Optional),
        arg("concise-output-format", "", "Boolean", Bool),
        arg("aligner", "E", "Implementation", Optional),
    ];
    addAlignmentArguments(&mut fields);
    fields.extend([
        arg(
            DRAGEN_PD_PAIR_HMM_IMPLEMENTATION_LONG_NAME,
            "pdPpairHMM",
            "Implementation",
            Optional,
        ),
        arg("native-dragen-pd-pair-hmm-threads", "", "Integer", Optional),
        arg("native-dragen-pd-pair-avx-level", "", "AVXLevel", Optional),
        arg(
            "native-dragen-pd-pair-memory-limit",
            "",
            "Integer",
            Optional,
        ),
        arg(
            "native-dragen-pd-pair-open-mp-settings",
            "",
            "OpenMPSetting",
            Optional,
        ),
        arg(
            FLOW_HMM_ENGINE_MIN_INDEL_ADJUST_LONG_NAME,
            "",
            "Integer",
            Optional,
        ),
        arg(
            FLOW_HMM_ENGINE_FLAT_INSERTION_PENATLY_LONG_NAME,
            "",
            "Integer",
            Optional,
        ),
        arg(
            FLOW_HMM_ENGINE_FLAT_DELETION_PENATLY_LONG_NAME,
            "",
            "Integer",
            Optional,
        ),
    ]);
    fields.extend(gatk_tool::cli::ARGUMENTS.iter().copied().filter(|field| {
        if let Cardinality::ReadFilter(meta) = field.cardinality {
            if meta.owner.is_some_and(|owner| !discovered.contains(&owner)) {
                return false;
            }
        }
        field.name != "output"
    }));
    let (values, tags) = match usage.parse(env, &fields, raw, None)? {
        ParsedArguments::Help => {
            usage.print_help(env, TOOL)?;
            println!("Tool returned:\n0");
            return Ok(None);
        }
        ParsedArguments::Version => {
            crate::main_program::print_version_to_system_out(env)?;
            return Ok(None);
        }
        ParsedArguments::Values(v, t) => (v, t),
    };
    let mut fbargs = FlowBasedAlignmentArgumentCollection::default();
    let mut likelihoodArgs = LikelihoodEngineArgumentCollection::default();
    let mut haplotypesFa = None;
    let mut refHaplotypeName = None;
    let mut conciseOutputFormat = false;
    let mut alignerName = Some(Implementation::FlowBased);
    let mut pcrModelCleared = false;
    let mut common = Vec::new();
    let mut hasHaplotypes = false;
    let mut hasInput = false;
    let mut hasOutput = false;
    for (field, vs) in values {
        usage.validating = Some(field.name);
        let v = Value { field, values: &vs };
        match field.name {
            "haplotypes" => {
                program::validateGATKPaths(env, field, &vs)?;
                hasHaplotypes = true;
                haplotypesFa = vs.into_iter().next();
            }
            "ref-haplotype" => refHaplotypeName = vs.into_iter().next(),
            "concise-output-format" => conciseOutputFormat = v.flag(env)?,
            "aligner" => {
                alignerName = if vs.is_empty() {
                    None
                } else {
                    Some(v.likelihoodEngineImplementation(env)?)
                };
            }
            // Nullable enums that the walker accepts but never forwards.
            "pair-hmm-implementation"
            | DRAGEN_PD_PAIR_HMM_IMPLEMENTATION_LONG_NAME
            | "native-dragen-pd-pair-avx-level"
            | "native-dragen-pd-pair-open-mp-settings"
            | "likelihood-calculation-engine"
                if vs.is_empty() => {}
            "pcr-indel-model" if vs.is_empty() => pcrModelCleared = true,
            DRAGEN_PD_PAIR_HMM_IMPLEMENTATION_LONG_NAME => {
                likelihoodArgs.pdPairHMM = v.pdPairHMM(env)?
            }
            "native-dragen-pd-pair-hmm-threads" => {
                likelihoodArgs.pdPairHMMNativeArgs.pairHmmNativeThreads = v.integer(env)?
            }
            "native-dragen-pd-pair-avx-level" => {
                likelihoodArgs.pdPairHMMNativeArgs.avxLevel = v.avxLevel(env)?
            }
            "native-dragen-pd-pair-memory-limit" => {
                likelihoodArgs.pdPairHMMNativeArgs.memoryLimit = v.integer(env)?
            }
            "native-dragen-pd-pair-open-mp-settings" => {
                likelihoodArgs.pdPairHMMNativeArgs.openMP = v.openMPSetting(env)?
            }
            FLOW_HMM_ENGINE_MIN_INDEL_ADJUST_LONG_NAME => {
                likelihoodArgs.minUsableIndelScoreToUse = v.integer(env)?
            }
            FLOW_HMM_ENGINE_FLAT_INSERTION_PENATLY_LONG_NAME => {
                likelihoodArgs.flatInsertionPenatly = v.integer(env)?
            }
            FLOW_HMM_ENGINE_FLAT_DELETION_PENATLY_LONG_NAME => {
                likelihoodArgs.flatDeletionPenalty = v.integer(env)?
            }
            _ if v.bindAlignment(env, &mut fbargs, &mut likelihoodArgs)? => {}
            _ => {
                if field.name == "input" {
                    hasInput = !vs.is_empty();
                }
                if field.name == "output" {
                    hasOutput = true;
                }
                common.push((field, vs));
            }
        }
    }
    usage.validating = None;
    let options = Options::parse(env, &fields, &config, None, common, tags, &mut usage.enabled);
    if usage.enabled.is_some() {
        for (name, present, site) in [
            ("haplotypes", hasHaplotypes, At::Missing),
            ("output", hasOutput, At::Missing),
            ("input", hasInput, At::MissingCollection),
        ] {
            if !present {
                return Err(site.error(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                )));
            }
        }
    }
    let options = options?;
    Ok(Some(Command {
        haplotypesFa,
        refHaplotypeName,
        conciseOutputFormat,
        alignerName,
        fbargs,
        likelihoodArgs,
        pcrModelCleared,
        options,
        config,
    }))
}

fn callers(line: i32) -> CallerScope {
    let mut frames = program::runToolSites(line);
    frames.reverse();
    CallerScope::enter(&frames)
}

fn work(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool",
        "doWork",
        "GATKTool.java",
        line,
    )
}

fn failure(env: &mut JNIEnv, err: Failure) -> Failure {
    if env.exception_check().unwrap_or(false) {
        java_stack_trace::diagnostic(env, err, &CallerScope::frames())
    } else {
        err.at_callers(&CallerScope::frames())
    }
}

// Native failures have no Throwable for ReadWalker.apply_exception to extend.
// Obtain the JDK stream frames using the same SAMRecord and pipeline as the walker.
fn applyException(
    read: &mut crate::sam_record_read::ReadData,
    mut error: Failure,
) -> HtsResult<Failure> {
    use std::fmt::Write;
    if error.0 != 3 || read.env.exception_check()? {
        return Ok(error);
    }
    error = Site::new(READ_WALKER, "lambda$traverse$0", "ReadWalker.java", 100).native(error);
    let signal = read
        .env
        .new_object("java/lang/RuntimeException", "()V", &[])?;
    for frame in crate::jexl_expression_read_tag_value_filter::stream_frames(
        read.env, &read.obj, &signal, true,
    )? {
        let display = crate::reference_types::text(read.env, frame.as_obj(), "toString")?;
        write!(error.1, "\n\tat {display}").expect("writing a String");
    }
    Ok(error.at_runtime(&CallerScope::frames()))
}

impl Command {
    fn run(self, env: &mut JNIEnv) -> HtsResult<()> {
        let Self {
            haplotypesFa,
            refHaplotypeName,
            conciseOutputFormat,
            alignerName,
            fbargs,
            likelihoodArgs,
            pcrModelCleared,
            options,
            config,
        } = self;
        program::runConfiguredTool(env, OWNER, &config, &options, |env| {
            program::warnOnToolStatus(env, OWNER, TOOL, program::ToolStatus::Experimental)?;
            program::toolInfo(env, OWNER, "Initializing engine")?;
            let mut engine = None;
            let result = (|| -> HtsResult<()> {
                let mut meter = {
                    let _run = callers(148);
                    let _walker = CallerScope::enter(&[Site::new(
                        READ_WALKER, "onStartup", "ReadWalker.java", 51,
                    )]);
                    engine = Some(GATKTool::onStartup(env, &options).map_err(|e| {
                        if env.exception_check().unwrap_or(false) { failure(env, e) } else { e }
                    })?);
                    let _meter = CallerScope::enter(&[Site::new(
                        "org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 756,
                    )]);
                    GATKTool::initializeProgressMeter(
                        options.seconds_between_updates.unwrap_or(
                            crate::progress_meter::ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
                        ),
                        "reads",
                    ).map_err(|e| failure(env, e))?
                };
                let active = engine.as_ref().expect("initialized");
                if active.bounds.is_some() {
                    active.reads.setTraversalBounds(env, &options.inputs)?;
                }
                let _run = callers(150);
                program::toolInfo(env, OWNER, "Done initializing engine")?;
                let header = active.getHeaderForReads(env)?;
                let vm = env.get_java_vm()?;
                let (mut walker, mut aligner) = {
                    let _start = CallerScope::enter(&[work(1124)]);
                    let mut walker = Walker::onTraversalStartWithPaths(
                        env, options.output.as_deref(),
                        conciseOutputFormat, haplotypesFa.as_deref(), refHaplotypeName.as_deref(),
                    ).map_err(|e| failure(env, e))?;
                    if pcrModelCleared && alignerName == Some(Implementation::FlowBasedHMM) && fbargs.flowOrderCycleLength == 4 {
                        const HMM: &str = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedHMMEngine";
                        let npe = Failure(3, "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine$PCRErrorModel.hasRateFactor()\" because \"this.pcrErrorModel\" is null".into());
                        return Err(failure(env, npe.at_runtime(&[
                            Site::new(HMM, "initializePCRErrorModel", "FlowBasedHMMEngine.java", 153),
                            Site::new(HMM, "<init>", "FlowBasedHMMEngine.java", 82),
                            super::start(135),
                        ])));
                    }
                    let aligner = Walker::initializeAligner(env, &vm, alignerName, fbargs, likelihoodArgs)
                        .map_err(|e| failure(env, e))?;
                    walker.indexHaplotypes();
                    (walker, aligner)
                };
                meter.start(env)?;
                {
                    let _work = CallerScope::enter(&[work(1126)]);
                    options.read_filters.checkUserEnabledInstances()?;
                    crate::read_walker::traverse(env, active, &options, &header, OWNER, &mut meter, |read| {
                        let record = read.env.new_global_ref(&read.obj)?;
                        if walker.bufferRead(record) {
                            if let Err(e) = walker.scoreBatch(read.env, &mut aligner, &header, false) {
                                return Err(applyException(read, e)?);
                            }
                        }
                        Ok(())
                    })?;
                }
                meter.stop(env)?;
                let _finish = CallerScope::enter(&[work(1130)]);
                // An exact multiple of 50 still triggers a final empty batch.
                walker.scoreBatch(env, &mut aligner, &header, true).map_err(|e| failure(env, e))?;
                aligner.close(env)?;
                walker.close(env)
            })().map_err(|e| program::commandLineException(env, e));
            let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
            let close = engine.map_or(Ok(()), |v| v.close(env));
            result.and(shutdown).and(close)
        })
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    let mut usage = program::ToolUsage::default();
    match parse(env, args, &mut usage).and_then(|cmd| cmd.map_or(Ok(()), |cmd| cmd.run(env))) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => usage.report(env, TOOL, e),
    }
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|v| v.try_into().ok()).unwrap_or(1)),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
