//! PrintReadsHeader.traverse and the Rust command-line entry point for local header I/O.
use crate::command_line_program::{Argument, Cardinality};
use crate::gatk_tool::GATKTool;
use crate::reference_types::{hts_path, pending, Failure, HtsResult as Result};
use jni::JNIEnv;
use std::process::ExitCode;
#[allow(non_snake_case)]
fn requiresReads() -> bool {
    true
}

#[derive(Default)]
pub(crate) struct Options {
    pub(crate) inputs: Vec<String>,
    pub(crate) indices: Vec<String>,
    verbosity: Option<String>,
    pub(crate) cloud_data: Option<i32>,
    pub(crate) cloud_index: Option<i32>,
    retries: Option<i32>,
    payer: Option<String>,
    pub(crate) stringency: Option<String>,
    tmp_dir: Option<String>,
    quiet: bool,
    seconds_between_updates: Option<f64>,
    writers: crate::gatk_tool::WriterArguments,
    read_filters: crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
    use_jdk_inflater: Option<bool>,
    use_jdk_deflater: Option<bool>,
    pub(crate) disable_bam_index_caching: Option<bool>,
    pub(crate) disable_dictionary_validation: Option<bool>,
    pub(crate) output: Option<String>,
    pub(crate) reference: Option<String>,
    pub(crate) intervals: crate::interval_argument_collection::IntervalArgumentCollection,
    pub(crate) master: Option<String>,
}
fn bad_enum(field: &Argument, v: &str, options: &str) -> Failure {
    Failure(1,format!("Argument {} has a bad value: {v}. '{v}' is not a valid value for {}. Allowed values are {options}",field.name,field.kind))
}
impl Options {
    fn parse(
        env: &mut JNIEnv,
        fields: &[Argument],
        config: &crate::gatk_config::GATKConfig,
        values: Vec<(&Argument, Vec<String>)>,
        enabled: &mut Option<Vec<String>>,
    ) -> Result<Self> {
        let mut opt = Self::default();
        opt.verbosity = Some("INFO".to_owned());
        opt.read_filters.discovered = config.discoveredReadFilters();
        opt.retries = Some(config.gcsMaxRetries());
        opt.payer = Some(config.gcsProjectForRequesterPays().to_owned());
        opt.cloud_data = Some(config.cloudPrefetchBuffer());
        opt.cloud_index = Some(config.cloudIndexPrefetchBuffer());
        opt.writers.createOutputBamIndex = config.createOutputBamIndex();
        opt.writers.outputCramVersion = Some(config.outputCramVersion().to_owned());
        for (field, values) in values {
            crate::command_line_program::validateGATKPaths(env, field, &values)?;
            if let Cardinality::ReadFilter(meta) = field.cardinality {
                opt.read_filters
                    .setArgumentValues(env, field, meta, values)?;
                continue;
            }
            let val = values.first().map(String::as_str);
            let boolean = val.is_some_and(|v| v.eq_ignore_ascii_case("true"));
            let mut integer = || -> Result<i32> {
                let raw = val.unwrap_or("null");
                let string = env.new_string(raw)?;
                match env.call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&string).into()],
                ) {
                    Ok(value) => Ok(value.i()?),
                    Err(e) => {
                        if env.exception_check()? {
                            let exception = env.exception_occurred()?;
                            env.exception_clear()?;
                            if env.is_instance_of(&exception, "java/lang/NumberFormatException")? {
                                return Err(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.",field.name)));
                            }
                            env.throw(exception)?;
                        }
                        Err(e.into())
                    }
                }
            };
            match field.name {
                "seconds-between-progress-updates" => {
                    let v = val.unwrap_or("null");
                    let raw = env.new_string(v)?;
                    match env.call_static_method(
                        "java/lang/Double",
                        "parseDouble",
                        "(Ljava/lang/String;)D",
                        &[(&raw).into()],
                    ) {
                        Ok(n) => opt.seconds_between_updates = Some(n.d()?),
                        Err(e) => {
                            if env.exception_check()? {
                                let ex = env.exception_occurred()?;
                                env.exception_clear()?;
                                if env.is_instance_of(&ex, "java/lang/NumberFormatException")? {
                                    return Err(Failure(1,format!("Argument {} has a bad value: {v}. Failure constructing 'Double' from the string '{v}'.",field.name)));
                                }
                                env.throw(ex)?;
                            }
                            return Err(e.into());
                        }
                    }
                }
                "QUIET" => opt.quiet = boolean,
                "tmp-dir" => opt.tmp_dir = val.map(str::to_owned),
                "input" => opt.inputs = values,
                "read-index" => opt.indices = values,
                "output" => opt.output = val.map(str::to_owned),
                "reference" => opt.reference = val.map(str::to_owned),
                "sequence-dictionary" => opt.master = val.map(str::to_owned),
                "intervals" => opt.intervals.intervalStrings = values,
                "exclude-intervals" => opt.intervals.excludeIntervalStrings = values,
                "disable-bam-index-caching" => opt.disable_bam_index_caching = Some(boolean),
                "disable-sequence-dictionary-validation" => {
                    opt.disable_dictionary_validation = Some(boolean)
                }
                "use-jdk-deflater" => opt.use_jdk_deflater = Some(boolean),
                "use-jdk-inflater" => opt.use_jdk_inflater = Some(boolean),
                "gatk-config-file" => {}
                "verbosity" => {
                    if val.is_some_and(|v| !matches!(v, "ERROR" | "WARNING" | "INFO" | "DEBUG")) {
                        let cls = env.find_class("htsjdk/samtools/util/Log$LogLevel")?;
                        let opts = env
                            .call_static_method(
                                "org/broadinstitute/barclay/argparser/ArgumentDefinition",
                                "getEnumOptions",
                                "(Ljava/lang/Class;)Ljava/lang/String;",
                                &[(&cls).into()],
                            )?
                            .l()?;
                        return Err(bad_enum(
                            field,
                            val.unwrap(),
                            &crate::reference_types::text(env, &opts, "toString")?,
                        ));
                    }
                    opt.verbosity = val.map(str::to_owned);
                }
                "read-validation-stringency" => {
                    if val.is_some_and(|v| !matches!(v, "SILENT" | "LENIENT" | "STRICT")) {
                        let cls = env.find_class("htsjdk/samtools/ValidationStringency")?;
                        let opts = env
                            .call_static_method(
                                "org/broadinstitute/barclay/argparser/ArgumentDefinition",
                                "getEnumOptions",
                                "(Ljava/lang/Class;)Ljava/lang/String;",
                                &[(&cls).into()],
                            )?
                            .l()?;
                        return Err(bad_enum(
                            field,
                            val.unwrap(),
                            &crate::reference_types::text(env, &opts, "toString")?,
                        ));
                    }
                    opt.stringency = val.map(str::to_owned);
                }
                "interval-set-rule" => {
                    opt.intervals.intervalSetRule = val
                        .map(|v| {
                            v.parse().map_err(|_| {
                                bad_enum(field, v, "Possible values: {UNION, INTERSECTION} ")
                            })
                        })
                        .transpose()?
                }
                "interval-merging-rule" => {
                    opt.intervals.intervalMergingRule = val
                        .map(|v| {
                            v.parse().map_err(|_| {
                                bad_enum(field, v, "Possible values: {ALL, OVERLAPPING_ONLY} ")
                            })
                        })
                        .transpose()?
                }
                "interval-padding" => opt.intervals.intervalPadding = Some(integer()?),
                "interval-exclusion-padding" => {
                    opt.intervals.intervalExclusionPadding = Some(integer()?)
                }
                "create-output-bam-index" => opt.writers.createOutputBamIndex = boolean,
                "create-output-bam-md5" => opt.writers.createOutputBamMD5 = boolean,
                "output-cram-version" => opt.writers.outputCramVersion = val.map(str::to_owned),
                "create-output-variant-index" => opt.writers.createOutputVariantIndex = boolean,
                "create-output-variant-md5" => opt.writers.createOutputVariantMD5 = boolean,
                "cloud-prefetch-buffer" => opt.cloud_data = Some(integer()?),
                "cloud-index-prefetch-buffer" => opt.cloud_index = Some(integer()?),
                "gcs-max-retries" => opt.retries = Some(integer()?),
                "gcs-project-for-requester-pays" => opt.payer = val.map(str::to_owned),
                "max-variants-per-shard" => {
                    opt.writers.maxVariantsPerShard = {
                        let n = integer()?;
                        if n < 0 {
                            return Err(Failure(
                                1,
                                format!(
                                    "Argument {} has a bad value: {n}. minimum allowed value 0",
                                    field.name
                                ),
                            ));
                        }
                        n
                    }
                }
                "lenient" => opt.writers.lenientVCFProcessing = boolean,
                "add-output-sam-program-record" => opt.writers.addOutputSAMProgramRecord = boolean,
                "add-output-vcf-command-line" => opt.writers.addOutputVCFCommandLine = boolean,
                "sites-only-vcf-output" => opt.writers.outputSitesOnlyVCFs = boolean,
                other => return Err(Failure(3, format!("Missing binding for {other}"))),
            }
        }
        opt.read_filters.validatePluginArgumentValues(env, fields)?;
        *enabled = Some(opt.read_filters.allowed());
        if opt.output.is_none() {
            return Err(Failure(
                1,
                "Argument output was missing: Argument 'output' is required".into(),
            ));
        }
        if requiresReads() && opt.inputs.is_empty() {
            return Err(Failure(
                1,
                "Argument input was missing: Argument 'input' is required".into(),
            ));
        }
        opt.read_filters.validateValues(fields)?;
        Ok(opt)
    }
}

fn traverse<'j>(env: &mut JNIEnv<'j>, engine: &GATKTool<'j>, output: &str) -> Result<()> {
    let header = engine.getHeaderForReads(env)?;
    let destination = hts_path(env, output)?;
    let stream = env
        .call_method(
            &destination,
            "getOutputStream",
            "()Ljava/io/OutputStream;",
            &[],
        )?
        .l()?;
    let writer = env.new_object(
        "java/io/OutputStreamWriter",
        "(Ljava/io/OutputStream;)V",
        &[(&stream).into()],
    )?;
    let codec = env.new_object("htsjdk/samtools/SAMTextHeaderCodec", "()V", &[])?;
    let encoded = env
        .call_method(
            &codec,
            "encode",
            "(Ljava/io/Writer;Lhtsjdk/samtools/SAMFileHeader;)V",
            &[(&writer).into(), (&header).into()],
        )
        .map_err(|e| pending(env, e.into()));
    let closed = env
        .call_method(&writer, "close", "()V", &[])
        .map_err(|e| pending(env, Failure(2, e.to_string())));
    encoded?;
    closed?;
    Ok(())
}

fn usage(
    env: &mut JNIEnv,
    config: &crate::gatk_config::GATKConfig,
    enabled: Option<&[String]>,
    fields: &[Argument],
) -> Result<String> {
    crate::command_line_program::getUsage(
        env,
        "PrintReadsHeader",
        "Prints the header from the input SAM/BAM/CRAM file to a textual output file",
        config,
        fields,
        enabled,
    )
    .map_err(|e| pending(env, e))
}
fn execute_in_jvm(args: Vec<String>, env: &mut JNIEnv) -> Result<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &args)
        .map_err(|e| {
            if e.0 == 2 {
                Failure(
                    2,
                    crate::command_line_program::printDecoratedUserException(&e.1),
                )
            } else {
                e
            }
        })?;
    if args
        .iter()
        .any(|a| matches!(a.as_str(), "-version" | "--version"))
    {
        println!("The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
        return Ok(());
    }
    crate::logging_utils::initialize(env)?;
    crate::read_walker::filter_options::header::checkPluginConstructors(
        config.read_filter_packages(),
    )?;
    let discovered = config.discoveredReadFilters();
    let fields = ARGUMENTS
        .iter()
        .copied()
        .filter(|arg| match arg.cardinality {
            Cardinality::ReadFilter(ref m) => m.owner.is_none_or(|p| discovered.contains(&p)),
            _ => true,
        })
        .collect::<Vec<_>>();
    let parsed = crate::command_line_program::parseDecodedArgs(env, &fields, args);
    use crate::command_line_program::ParsedArguments;
    let mut enabled = None;
    let options = match parsed {
        Ok(ParsedArguments::Help) => {
            eprint!("{}", usage(env, &config, None, &fields)?);
            println!("Tool returned:\n0");
            return Ok(());
        }
        Ok(ParsedArguments::Version) => {
            eprintln!("Version:4.7.0.0");
            println!("Tool returned:\n0");
            return Ok(());
        }
        Ok(ParsedArguments::Values(v)) => Options::parse(env, &fields, &config, v, &mut enabled),
        Err(e) => Err(e),
    };
    let options = match options {
        Ok(o) => o,
        Err(Failure(1, message)) => {
            eprintln!("{}", usage(env, &config, enabled.as_deref(), &fields)?);
            return Err(Failure(
                1,
                crate::command_line_program::printDecoratedUserException(&message),
            ));
        }
        Err(e) => return Err(e),
    };
    let result = (|| -> Result<()> {
        let start = crate::command_line_program::now(env)?;
        let verbosity = options.verbosity.as_deref().unwrap_or("");
        crate::logging_utils::setLoggingLevel(env, verbosity)?;
        crate::command_line_program::instanceMainPostParseArgs(
            env,
            options.tmp_dir.as_deref(),
            options.use_jdk_deflater.unwrap_or(false),
            options.use_jdk_inflater.unwrap_or(false),
        )?;
        let retries = options.retries.unwrap_or(20);
        crate::bucket_utils::setGlobalNIODefaultOptions(env, retries, options.payer.as_deref())?;
        use crate::command_line_program::{printCompletion, printStartupMessage, toolInfo};
        if !options.quiet {
            if let Err(e) = printStartupMessage(
                env,
                &start,
                retries,
                options.payer.as_deref(),
                verbosity,
                &config,
            ) {
                if env.exception_check()? {
                    let cause = env.exception_occurred()?;
                    env.exception_clear()?;
                    if !env.is_instance_of(&cause, "java/lang/Exception")? {
                        env.throw(cause)?;
                        return Err(e);
                    }
                } else {
                    return Err(e);
                }
            }
        }
        let mut engine = None;
        let execution = (|| -> Result<()> {
            toolInfo(env, "Initializing engine")?;
            engine = Some(GATKTool::onStartup(env, &options)?);
            let mut meter = crate::progress_meter::ProgressMeter::new(
                options.seconds_between_updates.unwrap_or(10.0),
            )?;
            toolInfo(env, "Done initializing engine")?;
            meter.start(env)?;
            let path = options.output.as_deref().expect("validated output");
            traverse(env, engine.as_ref().expect("initialized"), path)?;
            toolInfo(
                env,
                &format!("Successfully wrote reads header to destination: {path}"),
            )?;
            meter.stop(env)
        })()
        .map_err(|e| pending(env, e));
        let shutdown = toolInfo(env, "Shutting down engine");
        let closed = engine.map_or(Ok(()), |v| v.close(env));
        let done = if options.quiet {
            Ok(())
        } else {
            printCompletion(env, &start)
        };
        execution.and(shutdown).and(closed).and(done)
    })();
    result.map_err(|e| {
        let Failure(status, message) = pending(env, e);
        if status == 1 || status == 2 {
            Failure(
                status,
                crate::command_line_program::printDecoratedUserException(&message),
            )
        } else {
            Failure(status, message)
        }
    })
}
pub fn run(args: &[String]) -> ExitCode {
    run_with_args(args)
}
pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    run_with_args(args)
}
fn run_with_args(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    let result = crate::read_runtime::with_header_jvm(|env| {
        let raw = crate::command_line_program::platformArguments(env, args)?;
        match execute_in_jvm(raw, env) {
            Ok(()) => Ok(ExitCode::SUCCESS),
            Err(e) => {
                let Failure(status, message) = pending(env, e);
                crate::command_line_program::printErrorLine(env, &message)?;
                Ok(ExitCode::from(status))
            }
        }
    });
    match result {
        Ok(code) => code,
        Err(Failure(status, message)) => {
            eprintln!("{message}");
            ExitCode::from(status)
        }
    }
}

// Command-line metadata transcribed from the pinned input/tool argument declarations.
const ARGUMENTS: &[Argument] = &[
    crate::command_line_program::GATK_CONFIG_FILE,
    crate::command_line_program::VERBOSITY,
    crate::command_line_program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    crate::command_line_program::NIO_MAX_REOPENS,
    crate::gatk_tool::cloudIndexPrefetchBuffer,
    crate::gatk_tool::cloudPrefetchBuffer,
    crate::command_line_program::QUIET,
    crate::command_line_program::tmpDir,
    crate::gatk_tool::secondsBetweenProgressUpdates,
    crate::default_gatk_read_filter_argument_collection::userEnabledReadFilterNames,
    crate::default_gatk_read_filter_argument_collection::userEnabledInvertedReadFilterNames,
    crate::default_gatk_read_filter_argument_collection::userDisabledReadFilterNames,
    crate::default_gatk_read_filter_argument_collection::disableToolDefaultReadFilters,
    crate::ambiguous_base_read_filter::maxAmbiguousBaseFraction,
    crate::ambiguous_base_read_filter::maxAmbiguousBases,
    crate::jexl_expression_read_tag_value_filter::filterExpressions,
    crate::mate_distant_read_filter::mateTooDistantLength,
    crate::library_read_filter::libraryToKeep,
    crate::read_strand_filter::keepOnlyReverse,
    crate::read_walker::mapping_quality_filter::minMappingQualityScore,
    crate::read_walker::mapping_quality_filter::maxMappingQualityScore,
    crate::overclipped_read_filter::minAlignedBases,
    crate::overclipped_read_filter::doNotRequireSoftClipsOnBothEnds,
    crate::excessive_end_clipped_read_filter::maxClippedBases,
    crate::interval_overlap_read_filter::intervalStrings,
    crate::platform_unit_read_filter::blackListedLanes,
    crate::read_group_read_filter::readGroup,
    crate::read_group_black_list_read_filter::blackList,
    crate::soft_clipped_read_filter::maximumSoftClippedRatio,
    crate::soft_clipped_read_filter::maximumLeadingTrailingSoftClippedRatio,
    crate::read_walker::fragment_length_filter::maxFragmentLength,
    crate::read_walker::fragment_length_filter::minFragmentLength,
    crate::read_name_read_filter::readNames,
    crate::sample_read_filter::samplesToKeep,
    crate::read_tag_value_filter::readFilterTagName,
    crate::read_tag_value_filter::readFilterTagComp,
    crate::read_tag_value_filter::readFilterTagOp,
    crate::read_walker::read_length_filter::maxReadLength,
    crate::read_walker::read_length_filter::minReadLength,
    crate::platform_read_filter::PLFilterNames,
    crate::flow_based_t_p_attribute_valid_read_filter::maxHmer,

    crate::gatk_tool::disableBamIndexCaching,
    crate::gatk_tool::createOutputBamIndex,
    crate::gatk_tool::createOutputBamMD5,
    crate::gatk_tool::outputCramVersion,
    crate::gatk_tool::createOutputVariantIndex,
    crate::gatk_tool::createOutputVariantMD5,
    crate::gatk_tool::maxVariantsPerShard,
    crate::gatk_tool::lenientVCFProcessing,
    crate::gatk_tool::addOutputSAMProgramRecord,
    crate::gatk_tool::addOutputVCFCommandLine,
    crate::gatk_tool::outputSitesOnlyVCFs,


    crate::gatk_tool::masterSequenceDictionaryFilename,
    crate::interval_argument_collection::excludeIntervalStrings,
    crate::interval_argument_collection::intervalSetRule,
    crate::interval_argument_collection::intervalMergingRule,
    crate::interval_argument_collection::intervalPadding,
    crate::interval_argument_collection::intervalExclusionPadding,

    // cmdline/argumentcollections/RequiredReadInputArgumentCollection.readFilesNames
    Argument {name:"input",short:"I",kind:"GATKPath",cardinality:Cardinality::ManyRequired,doc:"BAM/SAM/CRAM file containing reads"},
    // tools/PrintReadsHeader.outputFile
    Argument {name:"output",short:"O",kind:"GATKPath",cardinality:Cardinality::Required,doc:"file to write the bam header to"},
    // cmdline/argumentcollections/SequenceDictionaryValidationArgumentCollection.disableSequenceDictionaryValidation
    Argument {name:"disable-sequence-dictionary-validation",short:"",kind:"Boolean",cardinality:Cardinality::Bool,doc:"If specified, do not check the sequence dictionaries from our inputs for compatibility. Use at your own risk!"},
    // cmdline/argumentcollections/OptionalIntervalArgumentCollection.intervalStrings
    Argument {name:"intervals",short:"L",kind:"String",cardinality:Cardinality::ManyOptional,doc:"One or more genomic intervals over which to operate"},
    // cmdline/argumentcollections/ReadInputArgumentCollection.readIndices
    Argument {name:"read-index",short:"",kind:"GATKPath",cardinality:Cardinality::ManyOptional,doc:"Indices to use for the read inputs. If specified, an index must be provided for every read input and in the same order as the read inputs. If this argument is not specified, the path to the index for each input will be inferred automatically."},
    // cmdline/argumentcollections/ReadInputArgumentCollection.readValidationStringency
    Argument {name:"read-validation-stringency",short:"VS",kind:"ValidationStringency",cardinality:Cardinality::Stringency,doc:"Validation stringency for all SAM/BAM/CRAM/SRA files read by this program.  The default stringency value SILENT can improve performance when processing a BAM file in which variable-length data (read, qualities, tags) do not otherwise need to be decoded."},
    // cmdline/argumentcollections/OptionalReferenceInputArgumentCollection.referenceInputPathSpecifier
    Argument {name:"reference",short:"R",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"Reference sequence"},
    // cmdline/CommandLineProgram.useJdkDeflater
    Argument {name:"use-jdk-deflater",short:"jdk-deflater",kind:"Boolean",cardinality:Cardinality::Bool,doc:"Whether to use the JdkDeflater (as opposed to IntelDeflater)"},
    // cmdline/CommandLineProgram.useJdkInflater
    Argument {name:"use-jdk-inflater",short:"jdk-inflater",kind:"Boolean",cardinality:Cardinality::Bool,doc:"Whether to use the JdkInflater (as opposed to IntelInflater)"},
];
