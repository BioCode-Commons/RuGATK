//! The command line, streaming output and ReadWalker lifecycle for AddFlowSNVQuality.
#![allow(non_snake_case)]

use crate::{
    add_flow_snv_quality::AddFlowSNVQuality,
    add_flow_snv_quality_argument_collection::*,
    command_line_program::{
        self as program, Argument, ArgumentDisplay, ArgumentExceptionSite as At,
        Cardinality::{self, Bool, BoolTrue, ManyOptional, Optional},
        ParsedArguments,
    },
    flow_based_argument_collection::*,
    gatk_tool::{self, cli::Options, GATKTool},
    haplotype_caller_argument_collection::Value,
    java_stack_trace::{self, AtJavaSite, CallerScope, Site},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{Failure, HtsResult},
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsString, process::ExitCode};

const TOOL: &str = "AddFlowSNVQuality";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.featuremapping.AddFlowSNVQuality";
const READ_WALKER: &str = "org.broadinstitute.hellbender.engine.ReadWalker";
const GATK_TOOL: &str = "org.broadinstitute.hellbender.engine.GATKTool";

// Barclay uses the field declaration order first for explicit arguments, then defaults.
// This order and the Java numeric rendering are observable in the SAM @PG record.
const ARGUMENTS: &[(Argument, &str)] = &[
    (arg("output", "O", "GATKPath", Optional), "null"),
    (arg(FLOW_USE_T0_TAG, "", "Boolean", Bool), "false"),
    (
        arg(REMOVE_LONGER_THAN_ONE_INDELS_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (
        arg(REMOVE_ONE_TO_ZERO_PROBS_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (
        arg(NUMBER_OF_POSSIBLE_PROBS_LONG_NAME, "", "Integer", Optional),
        "121",
    ),
    (
        arg(FILLING_VALUE_LONG_NAME, "", "Double", Optional),
        "0.001",
    ),
    (
        arg(SYMMETRIC_INDELS_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (
        arg(REPORT_INS_OR_DEL_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (
        arg(DISALLOW_LARGER_PROBS_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (arg(LUMP_PROBS_LONG_NAME, "", "Boolean", Bool), "false"),
    (
        arg(RETAIN_MAX_N_PROBS_BASE_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (arg(PROB_SF_LONG_NAME, "", "Integer", Optional), "10"),
    (
        arg(FLOW_ORDER_CYCLE_LENGTH_LONG_NAME, "", "Integer", Optional),
        "4",
    ),
    (
        arg(FLOW_MATRIX_MODS_LONG_NAME, "", "String", Optional),
        "null",
    ),
    (
        arg(FLOW_KEEP_BOUNDARY_FLOWS_LONG_NAME, "", "Boolean", Bool),
        "false",
    ),
    (
        arg(MAX_PHRED_SCORE_FULL_NAME, "", "Double", Optional),
        "NaN",
    ),
    (
        arg(
            KEEP_SUPPLEMENTARY_ALIGNMENTS_FULL_NAME,
            "",
            "Boolean",
            BoolTrue,
        ),
        "true",
    ),
    (
        arg(INCLUDE_QC_FAILED_READ_FULL_NAME, "", "Boolean", BoolTrue),
        "true",
    ),
    (
        arg(SNVQ_MODE_FULL_NAME, "", "SnvqModeEnum", Optional),
        "Geometric",
    ),
    (
        arg(OUTPUT_QUALITY_ATTRIBUTE_FULL_NAME, "", "String", Optional),
        "null",
    ),
    (
        arg(DEBUG_READ_NAME_FULL_NAME, "", "String", ManyOptional),
        "null",
    ),
    (
        arg(DEBUG_COLLECT_STATS_INTO_FULL_NAME, "", "String", Optional),
        "null",
    ),
];

struct Command {
    fbargs: FlowBasedArgumentCollection,
    aqArgs: AddFlowSNVQualityArgumentCollection,
    options: Options,
    config: crate::gatk_config::GATKConfig,
}

fn mode(v: Option<&String>) -> HtsResult<Option<SnvqModeEnum>> {
    use SnvqModeEnum::*;
    Ok(match v.map(String::as_str) {
        None => None,
        Some("Legacy") => Some(Legacy),
        Some("Optimistic") => Some(Optimistic),
        Some("Pessimistic") => Some(Pessimistic),
        Some("Geometric") => Some(Geometric),
        Some(raw) => return Err(At::InvalidEnum.error(Failure(1, format!(
            "Argument {SNVQ_MODE_FULL_NAME} has a bad value: {raw}. '{raw}' is not a valid value for SnvqModeEnum. Allowed values are Possible values: {{Legacy, Optimistic, Pessimistic, Geometric}} "
        )))),
    })
}

fn parse(
    env: &mut JNIEnv,
    args: &[OsString],
    usage: &mut program::ToolUsage,
) -> HtsResult<Option<Command>> {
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
    let mut fields = ARGUMENTS.iter().map(|(f, _)| *f).collect::<Vec<_>>();
    fields.extend(gatk_tool::cli::ARGUMENTS.iter().copied().filter(|field| {
        if let Cardinality::ReadFilter(meta) = field.cardinality {
            if meta.owner.is_some_and(|owner| !discovered.contains(&owner)) {
                return false;
            }
        }
        field.name != "output"
    }));
    let mut display = ArgumentDisplay::default();
    let (values, tags) =
        match usage.parse(env, &fields, raw, Some(&mut display))? {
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
    let omitProgram = values.iter().any(|(field, vs)| {
        field.name == "add-output-sam-program-record"
            && vs.first().is_some_and(|v| v.eq_ignore_ascii_case("false"))
    });
    let command = if omitProgram {
        String::new()
    } else {
        let mut defaults = ARGUMENTS
            .iter()
            .map(|(f, d)| (f.name, *d))
            .collect::<Vec<_>>();
        defaults.extend(
            gatk_tool::DECLARATIONS
                .iter()
                .copied()
                .filter(|(name, _)| *name != "output"),
        );
        program::getCommandLine(env, TOOL, &defaults, &fields, &config, &values, &display)?
    };
    let mut fbargs = FlowBasedArgumentCollection::default();
    let mut aqArgs = AddFlowSNVQualityArgumentCollection::default();
    let mut common = Vec::new();
    let mut hasInput = false;
    let mut hasOutput = false;
    for (field, vs) in values {
        usage.validating = Some(field.name);
        let v = Value { field, values: &vs };
        match field.name {
            FLOW_USE_T0_TAG => fbargs.useT0Tag = v.flag(env)?,
            REMOVE_LONGER_THAN_ONE_INDELS_LONG_NAME => {
                fbargs.removeLongerThanOneIndels = v.flag(env)?
            }
            REMOVE_ONE_TO_ZERO_PROBS_LONG_NAME => fbargs.removeOneToZeroProbs = v.flag(env)?,
            NUMBER_OF_POSSIBLE_PROBS_LONG_NAME => {
                fbargs.probabilityQuantization = v.integer(env)?
            }
            FILLING_VALUE_LONG_NAME => fbargs.fillingValue = v.double(env)?,
            SYMMETRIC_INDELS_LONG_NAME => fbargs.symmetricIndels = v.flag(env)?,
            REPORT_INS_OR_DEL_LONG_NAME => fbargs.onlyInsOrDel = v.flag(env)?,
            DISALLOW_LARGER_PROBS_LONG_NAME => fbargs.disallowLargerProbs = v.flag(env)?,
            LUMP_PROBS_LONG_NAME => fbargs.lumpProbs = v.flag(env)?,
            RETAIN_MAX_N_PROBS_BASE_LONG_NAME => fbargs.retainMaxNProbs = v.flag(env)?,
            PROB_SF_LONG_NAME => fbargs.probabilityScalingFactor = v.integer(env)?,
            FLOW_ORDER_CYCLE_LENGTH_LONG_NAME => fbargs.flowOrderCycleLength = v.integer(env)?,
            FLOW_MATRIX_MODS_LONG_NAME => {
                fbargs.flowMatrixMods = vs
                    .first()
                    .map(|s| env.new_string(s).and_then(|s| env.new_global_ref(s)))
                    .transpose()?;
            }
            FLOW_KEEP_BOUNDARY_FLOWS_LONG_NAME => fbargs.keepBoundaryFlows = v.flag(env)?,
            MAX_PHRED_SCORE_FULL_NAME => aqArgs.maxPhredScore = v.double(env)?,
            KEEP_SUPPLEMENTARY_ALIGNMENTS_FULL_NAME => {
                aqArgs.keepSupplementaryAlignments = v.flag(env)?
            }
            INCLUDE_QC_FAILED_READ_FULL_NAME => aqArgs.includeQcFailedReads = v.flag(env)?,
            SNVQ_MODE_FULL_NAME => aqArgs.snvMode = mode(vs.first())?,
            OUTPUT_QUALITY_ATTRIBUTE_FULL_NAME => {
                aqArgs.outputQualityAttribute = vs.into_iter().next()
            }
            DEBUG_READ_NAME_FULL_NAME => aqArgs.debugReadName = vs,
            DEBUG_COLLECT_STATS_INTO_FULL_NAME => {
                aqArgs.debugCollectStatsInto = vs.into_iter().next()
            }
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
    let mut options = options?;
    options.command_line = command;
    Ok(Some(Command {
        fbargs,
        aqArgs,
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

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "AddFlowSNVQuality.java", line)
}

fn onTraversalStart<'j>(
    env: &mut JNIEnv<'j>,
    active: &GATKTool<'j>,
    options: &Options,
) -> HtsResult<crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter> {
    if options.output.is_none() {
        // A present "-O null" reaches GATKTool.createSAMWriter. With a reference,
        // the short-circuit CRAM guard skips the first dereference.
        let (method, line) = if options.referenceArguments.getReferenceSpecifier().is_none() {
            ("isCram", 862)
        } else {
            ("toPath", 868)
        };
        let message = format!("java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.{method}()\" because \"outputPathSpecifier\" is null");
        return Err(Failure(3, message).at_runtime(&[
            Site::new(GATK_TOOL, "createSAMWriter", "GATKTool.java", line),
            site("onTraversalStart", 83),
        ]));
    }
    active
        .createSAMWriter(env, options, "GATK AddFlowSNVQuality", true)
        .at_pending(env, site("onTraversalStart", 83))
}

fn doWork<'j>(
    env: &mut JNIEnv<'j>,
    active: &GATKTool<'j>,
    options: &Options,
    meter: &mut crate::progress_meter::ProgressMeter,
    mut walker: AddFlowSNVQuality,
) -> HtsResult<()> {
    let mut outputWriter = None;
    let (result, primary) = java_stack_trace::capture_diagnostic(|| -> HtsResult<()> {
        let writer = {
            let _start = CallerScope::enter(&[work(1124)]);
            onTraversalStart(env, active, options).map_err(|e| failure(env, e))?
        };
        let output = outputWriter.insert(writer);
        meter.start(env)?;
        {
            let _work = CallerScope::enter(&[work(1126)]);
            options.read_filters.checkUserEnabledInstances()?;
            crate::read_walker::traverse(
                env,
                active,
                options,
                &output.header,
                OWNER,
                meter,
                |read| match walker.apply(read, output.header.as_obj()) {
                    Ok(true) => output
                        .addRead(read)
                        .at_pending(read.env, site("apply", 131)),
                    Ok(false) => Ok(()),
                    Err(e) => Err(applyException(read, e)?),
                },
            )?;
        }
        meter.stop(env)
    });
    // GATKTool closes after partial traversals too. A second failure must not hide
    // the original read error. Stats are emitted only after a successful writer close.
    let (closed, secondary) = java_stack_trace::capture_diagnostic(|| -> HtsResult<()> {
        let _close = CallerScope::enter(&[work(if result.is_err() { 1123 } else { 1131 })]);
        if let Some(output) = outputWriter {
            output
                .close_at(env, site("closeTool", 90))
                .map_err(|e| failure(env, e))?;
        }
        walker.printStats(env).map_err(|e| failure(env, e))
    });
    java_stack_trace::finish_writer_resource(env, result, primary, closed, secondary)
}

impl Command {
    fn run(self, env: &mut JNIEnv) -> HtsResult<()> {
        let Self {
            fbargs,
            aqArgs,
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
                        READ_WALKER,
                        "onStartup",
                        "ReadWalker.java",
                        51,
                    )]);
                    engine = Some(GATKTool::onStartup(env, &options).map_err(|e| {
                        if env.exception_check().unwrap_or(false) {
                            failure(env, e)
                        } else {
                            e
                        }
                    })?);
                    let _meter = CallerScope::enter(&[Site::new(
                        GATK_TOOL,
                        "onStartup",
                        "GATKTool.java",
                        756,
                    )]);
                    GATKTool::initializeProgressMeter(
                        options.seconds_between_updates.unwrap_or(
                            crate::progress_meter::ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
                        ),
                        "reads",
                    )
                    .map_err(|e| failure(env, e))?
                };
                let active = engine.as_ref().expect("initialized");
                if active.bounds.is_some() {
                    active.reads.setTraversalBounds(env, &options.inputs)?;
                }
                let _run = callers(150);
                program::toolInfo(env, OWNER, "Done initializing engine")?;
                let walker = AddFlowSNVQuality::new(fbargs, aqArgs);
                doWork(env, active, &options, &mut meter, walker)
            })()
            .map_err(|e| program::commandLineException(env, e));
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
