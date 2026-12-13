//! ShiftFasta from GATK 4.7.0.0. Reference bases are normalized by the
//! GATK rules before being sent to the original HTSJDK FASTA writer.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    java_stack_trace::{self, Site},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{dictionary, exception_if, get_sequences, text, Failure, HtsResult},
    required_reference_input_argument_collection::RequiredReferenceInputArgumentCollection,
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};
use std::process::ExitCode;

const TOOL: &str = "ShiftFasta";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.fasta.ShiftFasta";
const WRITER: &str = "htsjdk/samtools/reference/FastaReferenceWriter";
const BUILDER: &str = "htsjdk/samtools/reference/FastaReferenceWriterBuilder";
const SUMMARY: &str = "Create a new fasta starting at the shift-offset +1 position and a shift_back chain file that can be used with the Liftover tool. It will shift all contigs by default.";
const SHIFT_BACK_OUTPUT: &str = "shift-back-output";
const SHIFT_OFFSET_LIST: &str = "shift-offset-list";
const INTERAL_FILE_NAME: &str = "interval-file-name";
const LINE_WIDTH_LONG_NAME: &str = "line-width";

struct Options {
    reference: RequiredReferenceInputArgumentCollection,
    output: String,
    shiftBackOutput: String,
    shiftOffsets: Vec<i32>,
    intervalFilename: Option<String>,
    basesPerLine: i32,
    engine: crate::gatk_tool::cli::Options,
}

#[derive(Default)]
struct ShiftFasta<'j> {
    refWriter: JObject<'j>,
    chainFileWriter: JObject<'j>,
    intervalRegularWriter: JObject<'j>,
    intervalShiftedWriter: JObject<'j>,
    chainId: i32,
}

fn decorate(
    env: &mut JNIEnv,
    error: Failure,
    method: &'static str,
    line: i32,
    do_work: i32,
) -> Failure {
    let frames = [
        Site::new(OWNER, method, "ShiftFasta.java", line),
        Site::new(
            "org.broadinstitute.hellbender.engine.GATKTool",
            "doWork",
            "GATKTool.java",
            do_work,
        ),
        Site::new(
            "org.broadinstitute.hellbender.cmdline.CommandLineProgram",
            "runTool",
            "CommandLineProgram.java",
            150,
        ),
        Site::new(
            "org.broadinstitute.hellbender.cmdline.CommandLineProgram",
            "instanceMainPostParseArgs",
            "CommandLineProgram.java",
            203,
        ),
        Site::new(
            "org.broadinstitute.hellbender.cmdline.CommandLineProgram",
            "instanceMain",
            "CommandLineProgram.java",
            222,
        ),
        Site::new(
            "org.broadinstitute.hellbender.Main",
            "runCommandLineProgram",
            "Main.java",
            166,
        ),
        Site::new(
            "org.broadinstitute.hellbender.Main",
            "mainEntry",
            "Main.java",
            209,
        ),
        Site::new(
            "org.broadinstitute.hellbender.Main",
            "main",
            "Main.java",
            306,
        ),
    ];
    java_stack_trace::diagnostic(env, error, &frames)
}

fn fileWriter<'j>(env: &mut JNIEnv<'j>, file: &str) -> HtsResult<JObject<'j>> {
    let file = env.new_string(file)?;
    Ok(env.new_object(
        "java/io/FileWriter",
        "(Ljava/lang/String;)V",
        &[(&file).into()],
    )?)
}

fn append(env: &mut JNIEnv, file: &JObject, contents: &str) -> HtsResult<()> {
    let contents = env.new_string(contents)?;
    env.call_method(
        file,
        "append",
        "(Ljava/lang/CharSequence;)Ljava/io/Writer;",
        &[(&contents).into()],
    )?;
    Ok(())
}

fn writeError(env: &mut JNIEnv, error: Failure, stage: &str) -> Failure {
    if let Ok(Some(ex)) = exception_if(env, "java/io/IOException") {
        if let Ok(message) = text(env, &ex, "getMessage") {
            return Failure(2, format!("Failed to write {stage} due to {message}"));
        }
    }
    error
}

impl<'j> ShiftFasta<'j> {
    fn onTraversalStart(&mut self, env: &mut JNIEnv<'j>, opts: &Options) -> HtsResult<()> {
        self.chainId = 1;
        let file = crate::io_utils::getPath(env, &opts.output)?;
        let opened = (|| -> HtsResult<()> {
            let builder = env.new_object(BUILDER, "()V", &[])?;
            env.call_method(
                &builder,
                "setFastaFile",
                "(Ljava/nio/file/Path;)Lhtsjdk/samtools/reference/FastaReferenceWriterBuilder;",
                &[(&file).into()],
            )?;
            env.call_method(
                &builder,
                "setBasesPerLine",
                "(I)Lhtsjdk/samtools/reference/FastaReferenceWriterBuilder;",
                &[opts.basesPerLine.into()],
            )?;
            self.refWriter = env
                .call_method(
                    &builder,
                    "build",
                    "()Lhtsjdk/samtools/reference/FastaReferenceWriter;",
                    &[],
                )?
                .l()?;
            self.chainFileWriter = fileWriter(env, &opts.shiftBackOutput)?;
            if let Some(base) = &opts.intervalFilename {
                self.intervalRegularWriter = fileWriter(env, &format!("{base}.intervals"))?;
                self.intervalShiftedWriter = fileWriter(env, &format!("{base}.shifted.intervals"))?;
            }
            Ok(())
        })();
        if let Err(e) = opened {
            if let Some(ex) = exception_if(env, "java/io/IOException")? {
                let message = text(env, &ex, "getMessage")?;
                return Err(Failure(
                    2,
                    format!(
                        "Couldn't create {}, encountered exception: {message}",
                        opts.output
                    ),
                ));
            }
            return Err(decorate(env, e, "onTraversalStart", 108, 1124));
        }
        Ok(())
    }
    fn traverse(&mut self, env: &mut JNIEnv, reference: &JObject, opts: &Options) -> HtsResult<()> {
        let dict = dictionary(env, reference)?;
        if env
            .call_method(&dict, "getReferenceLength", "()J", &[])?
            .j()?
            > i64::from(i32::MAX)
        {
            return Err(Failure(2, "Bad input: Reference length is too long".into()));
        }
        let contigs = get_sequences(env, &dict)?;
        if !opts.shiftOffsets.is_empty() && opts.shiftOffsets.len() != contigs.len() {
            return Err(Failure(2,format!("Bad input: Shift offset list size {} must equal number of contigs in the reference {}",opts.shiftOffsets.len(),contigs.len())));
        }
        for (i, (name, length)) in contigs.iter().enumerate() {
            let offset = opts.shiftOffsets.get(i).copied().unwrap_or(*length / 2);
            env.with_local_frame(32, |env| {
                self.shiftContig(env, reference, name, *length, offset, opts)
            })?;
        }
        Ok(())
    }
    fn shiftContig(
        &mut self,
        env: &mut JNIEnv,
        reference: &JObject,
        name: &str,
        length: i32,
        offset: i32,
        opts: &Options,
    ) -> HtsResult<()> {
        if offset <= 0 || offset >= length {
            return program::toolInfo(env,OWNER,&format!("not shifting config {name} because shift offset {offset} is not between 1-{length}"));
        }
        let jname = env.new_string(name)?;
        let seq = env
            .call_method(
                reference,
                "getSubsequenceAt",
                "(Ljava/lang/String;JJ)Lhtsjdk/samtools/reference/ReferenceSequence;",
                &[(&jname).into(), 1i64.into(), i64::from(length).into()],
            )?
            .l()?;
        let data = JByteArray::from(env.call_method(&seq, "getBases", "()[B", &[])?.l()?);
        let mut bases = env.convert_byte_array(data)?;
        bases.make_ascii_uppercase();
        crate::base_utils::convertIUPACtoN(&mut bases, true, false).map_err(|e| Failure(2, e))?;
        self.addToShiftedReference(
            env,
            &jname,
            opts.basesPerLine,
            &bases[..offset as usize],
            &bases[offset as usize..],
        )
        .map_err(|e| writeError(env, e, "shifted reference"))?;
        self.addToChainFile(env, name, length, offset, bases.len() as i32)
            .map_err(|e| writeError(env, e, "chainFile"))?;
        if opts.intervalFilename.is_some() {
            self.addToIntervalFiles(env, name, offset, length)
                .map_err(|e| writeError(env, e, "interval files"))?;
        }
        Ok(())
    }
    fn addToShiftedReference(
        &self,
        env: &mut JNIEnv,
        name: &JObject,
        width: i32,
        start: &[u8],
        end: &[u8],
    ) -> HtsResult<()> {
        env.call_method(
            &self.refWriter,
            "startSequence",
            "(Ljava/lang/String;I)Lhtsjdk/samtools/reference/FastaReferenceWriter;",
            &[name.into(), width.into()],
        )?;
        for part in [end, start] {
            let bytes = env.byte_array_from_slice(part)?;
            env.call_method(
                &self.refWriter,
                "appendBases",
                "([B)Lhtsjdk/samtools/reference/FastaReferenceWriter;",
                &[(&bytes).into()],
            )?;
        }
        Ok(())
    }
    fn createChainString(
        name: &str,
        score: i32,
        length: i32,
        span: (i32, i32),
        shifted: (i32, i32),
        id: i32,
    ) -> String {
        format!(
            "chain\t{score}\t{name}\t{length}\t+\t{}\t{}\t{name}\t{length}\t+\t{}\t{}\t{id}",
            shifted.0, shifted.1, span.0, span.1
        )
    }
    fn addToChainFile(
        &mut self,
        env: &mut JNIEnv,
        name: &str,
        length: i32,
        offset: i32,
        bases: i32,
    ) -> HtsResult<()> {
        let back = bases - offset;
        for (score, span, shifted, size) in [
            (back, (offset, bases), (0, back), back),
            (offset - 1, (0, offset), (back, bases), offset),
        ] {
            let chain = Self::createChainString(name, score, length, span, shifted, self.chainId);
            self.chainId = self.chainId.wrapping_add(1);
            append(env, &self.chainFileWriter, &chain)?;
            append(env, &self.chainFileWriter, &format!("\n{size}\n\n"))?;
        }
        Ok(())
    }
    fn addToIntervalFiles(
        &self,
        env: &mut JNIEnv,
        name: &str,
        offset: i32,
        length: i32,
    ) -> HtsResult<()> {
        let start = offset / 2;
        let end = start + length / 2 - 1;
        append(
            env,
            &self.intervalRegularWriter,
            &format!("{name}:{start}-{end}\n"),
        )?;
        append(
            env,
            &self.intervalShiftedWriter,
            &format!("{name}:{start}-{}\n", end + length % 2),
        )
    }
    fn closeTool(&self, env: &mut JNIEnv) -> HtsResult<()> {
        for (writer, line, description) in [
            (&self.refWriter, 224, "fasta"),
            (&self.chainFileWriter, 231, "chain file"),
            (&self.intervalRegularWriter, 238, "intervals"),
            (&self.intervalShiftedWriter, 241, "intervals"),
        ] {
            if writer.is_null() {
                continue;
            }
            if let Err(e) = env.call_method(writer, "close", "()V", &[]) {
                if let Some(ex) = exception_if(env, "java/io/IOException")? {
                    let msg = text(env, &ex, "getMessage")?;
                    return Err(Failure(
                        2,
                        format!("Failed to write {description} due to {msg}"),
                    ));
                }
                return Err(decorate(env, e.into(), "closeTool", line, 1131));
            }
        }
        Ok(())
    }
}

const FIELDS: &[Argument] = &[
    Argument { name:"output",short:"O",kind:"String",cardinality:Cardinality::Required,doc:"Path to write the output fasta to" },
    crate::required_reference_input_argument_collection::referenceInputPathSpecifier,
    Argument { name:SHIFT_BACK_OUTPUT,short:"",kind:"String",cardinality:Cardinality::Required,doc:"Path to write the shift_back file to" },
    Argument { name:SHIFT_OFFSET_LIST,short:"",kind:"Integer",cardinality:Cardinality::ManyOptional,doc:"Number of bases to skip in the reference before starting the shifted reference. If the reference contains multiple contigs, a value should be specified for each contig. For example, if 300 is specified, the new fasta will start at the 301th base (count starting at 1).If not specified, each contig will be shifted by half the number of bases. To skip the shifting of a contig, specify 0 in the list." },
    Argument { name:INTERAL_FILE_NAME,short:"",kind:"String",cardinality:Cardinality::Optional,doc:"Base name for interval files. Intervals will be midway between beginning and computed offset. If not specified, no interval files will be written." },
    Argument { name:LINE_WIDTH_LONG_NAME,short:"",kind:"Integer",cardinality:Cardinality::ReleaseDefault("60"),doc:"Maximum length of sequence to write per line" },
    Argument { name:"input",short:"I",kind:"GATKPath",cardinality:Cardinality::ManyOptional,doc:"BAM/SAM/CRAM file containing reads" },
];

impl Options {
    fn parse(
        env: &mut JNIEnv,
        config: &crate::gatk_config::GATKConfig,
        values: Vec<(&Argument, Vec<String>)>,
        fields: &[Argument],
        path_tags: std::collections::BTreeMap<&'static str, Vec<Option<String>>>,
        enabled: &mut Option<Vec<String>>,
    ) -> HtsResult<Self> {
        let reference_tag = path_tags
            .get("reference")
            .and_then(|v| v.first())
            .cloned()
            .flatten();
        let shared = values
            .iter()
            .filter(|(field, _)| {
                !matches!(
                    field.name,
                    SHIFT_BACK_OUTPUT
                        | SHIFT_OFFSET_LIST
                        | INTERAL_FILE_NAME
                        | LINE_WIDTH_LONG_NAME
                )
            })
            .cloned()
            .collect();
        let mut reference = RequiredReferenceInputArgumentCollection::default();
        let mut offsets = Vec::new();
        let mut interval_filename = None;
        let mut width = env
            .get_static_field(WRITER, "DEFAULT_BASES_PER_LINE", "I")?
            .i()?;
        let mut output = None;
        let mut back = None;
        for (field, values) in values {
            let val = values.first().map(String::as_str);
            match field.name {
                "reference" => {
                    reference = RequiredReferenceInputArgumentCollection::new(
                        env,
                        val,
                        reference_tag.as_deref(),
                    )?
                }
                "output" => output = val.map(str::to_owned),
                SHIFT_BACK_OUTPUT => back = val.map(str::to_owned),
                SHIFT_OFFSET_LIST => {
                    for s in &values {
                        offsets.push(program::integerValue(env, field, Some(s))?)
                    }
                }
                INTERAL_FILE_NAME => interval_filename = val.map(str::to_owned),
                LINE_WIDTH_LONG_NAME => width = program::integerValue(env, field, val)?,
                _ => {}
            }
        }
        let missing = |name: &str| {
            Failure(
                1,
                format!("Argument {name} was missing: Argument '{name}' is required"),
            )
        };
        let mut engine = crate::gatk_tool::cli::Options::parse(
            env, fields, config, None, shared, path_tags, enabled,
        )?;
        engine.intervals.use_walker_logger = true;
        let output = output.ok_or_else(|| missing("output"))?;
        let shift_back = back.ok_or_else(|| missing(SHIFT_BACK_OUTPUT))?;
        if reference.getReferenceSpecifier().is_none() {
            return Err(missing("reference"));
        }
        Ok(Self {
            reference,
            output,
            shiftBackOutput: shift_back,
            shiftOffsets: offsets,
            intervalFilename: interval_filename,
            basesPerLine: width,
            engine,
        })
    }
}

fn execute<'j>(env: &mut JNIEnv<'j>, opts: &Options) -> HtsResult<()> {
    program::toolInfo(env, OWNER, "Initializing engine")?;
    let mut engine = None;
    let outcome = (|| -> HtsResult<()> {
        engine = crate::gatk_tool::GATKTool::onStartupWithOptionalReads(
            env,
            &opts.engine,
            &opts.reference,
        )?;
        let path = opts
            .reference
            .getReferencePath(env)?
            .ok_or_else(|| Failure(3, "Missing reference path".into()))?;
        crate::reference_file_source::with_reference_path(env, &path, |env, reference| {
            let mut meter = crate::gatk_tool::GATKTool::initializeProgressMeter(
                opts.engine.seconds_between_updates.unwrap_or(10.0),
                "records",
            )?;
            program::toolInfo(env, OWNER, "Done initializing engine")?;
            let mut tool = ShiftFasta::default();
            let result = (|| {
                tool.onTraversalStart(env, opts)?;
                meter.start(env)?;
                tool.traverse(env, reference, opts)?;
                meter.stop(env)
            })()
            .map_err(|e| program::commandLineException(env, e));
            let closed = tool.closeTool(env);
            result.and(closed)
        })
    })()
    .map_err(|e| program::commandLineException(env, e));
    let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
    let closed = engine.map_or(Ok(()), |engine| engine.close(env));
    outcome.and(shutdown).and(closed)
}

fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    if raw
        .iter()
        .any(|v| matches!(v.as_str(), "-version" | "--version"))
    {
        println!("The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
        return Ok(());
    }
    if embedded && !crate::main_program::discoverProgramPackage(env)? {
        return crate::main_program::unknownCommandInEmptyPackage(env, TOOL);
    }
    crate::logging_utils::initialize(env)?;
    crate::read_walker::filter_options::header::checkPluginConstructors(
        config.read_filter_packages(),
    )?;
    let discovered = config.discoveredReadFilters();
    let mut fields = crate::gatk_tool::cli::ARGUMENTS
        .iter()
        .copied()
        .filter(|a| !matches!(a.name, "input" | "reference" | "output"))
        .filter(|a| match a.cardinality {
            Cardinality::ReadFilter(ref f) => f.owner.is_none_or(|name| discovered.contains(&name)),
            _ => true,
        })
        .collect::<Vec<_>>();
    fields.extend_from_slice(FIELDS);
    let usage = |env: &mut JNIEnv, enabled: Option<&[String]>| -> HtsResult<String> {
        Ok(format!(
            "\n\n**BETA FEATURE - WORK IN PROGRESS**\n\n{}",
            program::getUsage(env, TOOL, SUMMARY, &config, &fields, enabled)?
        ))
    };
    let mut enabled = None;
    let opts = match program::parseDecodedArgs(env, &fields, raw) {
        Ok(program::ParsedArguments::Help) => {
            eprint!("{}", usage(env, None)?);
            println!("Tool returned:\n0");
            return Ok(());
        }
        Ok(program::ParsedArguments::Version) => {
            eprintln!("Version:4.7.0.0");
            println!("Tool returned:\n0");
            return Ok(());
        }
        Ok(program::ParsedArguments::Values(v, tags)) => {
            Options::parse(env, &config, v, &fields, tags, &mut enabled)
        }
        Err(e) => Err(e),
    };
    let opts = match opts {
        Err(e @ Failure(1, _)) => {
            eprintln!("{}", usage(env, enabled.as_deref())?);
            return Err(e);
        }
        other => other?,
    };
    let level = opts.engine.verbosity.as_deref().unwrap_or("");
    let retries = opts.engine.retries.unwrap_or(config.gcsMaxRetries());
    let start = program::now(env)?;
    crate::logging_utils::setLoggingLevel(env, level)?;
    program::instanceMainPostParseArgs(
        env,
        OWNER,
        opts.engine.tmp_dir.as_deref(),
        opts.engine.use_jdk_deflater.unwrap_or(false),
        opts.engine.use_jdk_inflater.unwrap_or(false),
    )?;
    crate::bucket_utils::setGlobalNIODefaultOptions(env, retries, opts.engine.payer.as_deref())?;
    if !opts.engine.quiet {
        if let Err(e) = program::printStartupMessage(
            env,
            OWNER,
            &start,
            retries,
            opts.engine.payer.as_deref(),
            level,
            &config,
        ) {
            if exception_if(env, "java/lang/Exception")?.is_none() {
                return Err(e);
            }
        }
    }
    let edge = "!".repeat(60);
    let warning=format!("\n\n\x1b[1m\x1b[31m   {edge}\n\n   Warning: {TOOL} is a BETA tool and is not yet ready for use in production\n\n   {edge}\x1b[0m\n\n");
    crate::logging_utils::log(env, OWNER, "warn", &warning)?;
    let result = execute(env, &opts).map_err(|e| program::commandLineException(env, e));
    let done = if opts.engine.quiet {
        Ok(())
    } else {
        program::printCompletion(env, OWNER, &start)
    };
    result.and(done)
}

pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    program::run_native_command(args, instanceMain)
}
