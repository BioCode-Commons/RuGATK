//! Compare a BAM/CRAM or VCF dictionary against one or more reference FASTAs.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    gatk_tool::{cli::Options as EngineOptions, GATKTool},
    read_input_argument_collection::ReadInputArgumentCollection,
    reference_pair::{ReferencePair, Status},
    reference_sequence_table::{
        Dictionaries, MD5CalculationMode, Reference, ReferenceSequenceTable,
    },
    reference_types::{dictionary, exception_if, get_sequences, text, Failure, HtsResult},
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    table_writer::TableWriter,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::{collections::HashSet, process::ExitCode};

const TOOL: &str = "CheckReferenceCompatibility";
const OWNER: &str = "org.broadinstitute.hellbender.tools.reference.CheckReferenceCompatibility";
const SUMMARY:&str="Check a BAM/VCF for compatibility against specified references and output a tab-delimited table detailing the compatibility status and relevant information about the status.";
const COLUMNS: &[&str] = &["Reference", "Compatibility", "Summary"];
const FIELDS:&[Argument]=&[
    Argument{name:"references-to-compare",short:"refcomp",kind:"GATKPath",cardinality:Cardinality::ManyRequired,doc:"Reference sequence file(s) to compare."},
    Argument{name:"variant",short:"V",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"A VCF file containing variants"},
    Argument{name:"output",short:"O",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"If specified, output reference sequence table in TSV format to this file. Otherwise print it to stdout."},
    Argument{name:"input",short:"I",kind:"GATKPath",cardinality:Cardinality::ManyOptional,doc:"BAM/SAM/CRAM file containing reads"},
];
struct Options {
    references: Vec<GlobalRef>,
    vcfPath: Option<GlobalRef>,
    output: Option<GlobalRef>,
    engine: EngineOptions,
}
impl Options {
    fn parse(
        env: &mut JNIEnv,
        config: &crate::gatk_config::GATKConfig,
        values: Vec<(&Argument, Vec<String>)>,
        fields: &[Argument],
        path_tags: std::collections::BTreeMap<&'static str, Vec<Option<String>>>,
        enabled: &mut Option<Vec<String>>,
    ) -> HtsResult<Self> {
        let mut references = Vec::new();
        let mut vcfPath = None;
        let mut output = None;
        let mut shared = Vec::new();
        for (field, vals) in values {
            if !matches!(field.name, "references-to-compare" | "output" | "variant") {
                shared.push((field, vals));
                continue;
            }
            for (i, value) in vals.iter().enumerate() {
                let tag = path_tags
                    .get(field.name)
                    .and_then(|v| v.get(i))
                    .and_then(Option::as_deref);
                let path = crate::gatk_path::parse(env, field.name, value, tag)?;
                let path = env.new_global_ref(path)?;
                match field.name {
                    "references-to-compare" => references.push(path),
                    "output" => output = Some(path),
                    _ => vcfPath = Some(path),
                }
            }
        }
        let mut engine =
            EngineOptions::parse(env, fields, config, None, shared, path_tags, enabled)?;
        engine.intervals.use_walker_logger = true;
        use crate::sequence_dictionary_validation_argument_collection::{
            NoValidationCollection, SequenceDictionaryValidationArgumentCollection,
        };
        engine
            .sequence_dictionary_validation_arguments
            .disableSequenceDictionaryValidation =
            !NoValidationCollection.performSequenceDictionaryValidation();
        if references.is_empty() {
            return Err(Failure(1,"Argument references-to-compare was missing: Argument 'references-to-compare' is required".into()));
        }
        Ok(Self {
            references,
            vcfPath,
            output,
            engine,
        })
    }
}
struct CheckReferenceCompatibility {
    queryDictionary: GlobalRef,
    queryDictionaryPath: Reference,
    md5sPresent: bool,
    dictionaries: Dictionaries,
}
struct CompatibilityRecord {
    reference: String,
    compatibilityStatus: &'static str,
    summary: String,
}
fn putDictionary(
    env: &mut JNIEnv,
    dicts: &mut Dictionaries,
    path: Reference,
    dict: GlobalRef,
) -> HtsResult<()> {
    for (p, value) in dicts.iter_mut() {
        if p.equals(env, &path)? {
            *value = dict;
            return Ok(());
        }
    }
    dicts.push((path, dict));
    Ok(())
}
fn checkedHeaderError(class: Option<&str>) -> Failure {
    use crate::java_stack_trace::Site;
    const VCF: &str = "htsjdk.variant.vcf.VCFHeader";
    let (msg,line)=match class {
        None=>(format!("java.lang.NullPointerException: Cannot invoke \"{VCF}.getSequenceDictionary()\" because \"header\" is null"),128),
        Some(name)=>{
            let loader=if name.starts_with("java.") {format!("{name} is in module java.base of loader 'bootstrap'; {VCF} is in unnamed module of loader 'app'")} else {format!("{name} and {VCF} are in unnamed module of loader 'app'")};
            (format!("java.lang.ClassCastException: class {name} cannot be cast to class {VCF} ({loader})"),127)
        }
    };
    [
        Site::new(
            OWNER,
            "initializeSequenceDictionaryForInput",
            "CheckReferenceCompatibility.java",
            line,
        ),
        Site::new(
            OWNER,
            "onTraversalStart",
            "CheckReferenceCompatibility.java",
            106,
        ),
        Site::new(
            "org.broadinstitute.hellbender.engine.GATKTool",
            "doWork",
            "GATKTool.java",
            1124,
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
    ]
    .into_iter()
    .fold(Failure(3, msg), |error, site| site.native(error))
}
impl CheckReferenceCompatibility {
    fn initializeSequenceDictionaryForInput<'j>(
        env: &mut JNIEnv<'j>,
        opts: &Options,
        reads: Option<&GATKTool<'j>>,
    ) -> HtsResult<Self> {
        let mut query = None;
        if let Some(reads) = reads {
            if opts.vcfPath.is_some() {
                return Err(Failure(
                    2,
                    "Bad input: Both BAM and VCF specified. Tool analyzes one input at a time."
                        .into(),
                ));
            }
            if opts.engine.inputs.len() > 1 {
                return Err(Failure(
                    2,
                    "Bad input: Tool analyzes one reads input at a time.".into(),
                ));
            }
            let header = reads.getHeaderForReads(env)?;
            let dict = dictionary(env, &header)?;
            let specs = opts.engine.readArguments.getReadPathSpecifiers(env)?;
            let path = env
                .call_method(specs, "get", "(I)Ljava/lang/Object;", &[0.into()])?
                .l()?;
            query = Some((Reference::new(env, &path)?, env.new_global_ref(dict)?));
        } else if let Some(path) = &opts.vcfPath {
            let raw = text(env, path.as_obj(), "toString")?;
            use crate::feature_data_source::{readFeatureHeader, FeatureHeader};
            let header = match readFeatureHeader(env, &raw)? {
                FeatureHeader::Java(object)
                    if !object.is_null()
                        && env.is_instance_of(&object, "htsjdk/variant/vcf/VCFHeader")? =>
                {
                    object
                }
                FeatureHeader::Java(object) if !object.is_null() => {
                    let cls = env.get_object_class(&object)?;
                    let name = text(env, &cls, "getName")?;
                    return Err(checkedHeaderError(Some(&name)));
                }
                FeatureHeader::Native(class) => return Err(checkedHeaderError(class)),
                FeatureHeader::Java(_) => return Err(checkedHeaderError(None)),
            };
            let dict = dictionary(env, &header)?;
            let reference = Reference::new(env, path.as_obj())?;
            let dict = env.new_global_ref(dict)?;
            query = Some((reference, dict));
        }
        let md5sPresent = match &query {
            Some((_, dict)) => Self::dictionaryHasMD5s(env, dict.as_obj())?,
            None => false,
        };
        let mut dictionaries: Dictionaries = query.iter().cloned().collect();
        for path in &opts.references {
            let nio = crate::gatk_path::toPath(env, path.as_obj())?;
            let dict = crate::reference_file_source::with_reference_path(env, &nio, |env, r| {
                let d = dictionary(env, r)?;
                Ok(env.new_global_ref(d)?)
            })?;
            let reference = Reference::new(env, path.as_obj())?;
            putDictionary(env, &mut dictionaries, reference, dict)?;
        }
        let (queryDictionaryPath, queryDictionary) =
            query.ok_or_else(|| Failure(2, "Bad input: No input provided.".into()))?;
        Ok(Self {
            queryDictionaryPath,
            queryDictionary,
            md5sPresent,
            dictionaries,
        })
    }
    fn dictionaryHasMD5s(env: &mut JNIEnv, dict: &JObject) -> HtsResult<bool> {
        let n = env.call_method(dict, "size", "()I", &[])?.i()?;
        for i in 0..n {
            let missing = env.with_local_frame(6, |env| -> HtsResult<bool> {
                let rec = env
                    .call_method(
                        dict,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[i.into()],
                    )?
                    .l()?;
                Ok(env
                    .call_method(rec, "getMd5", "()Ljava/lang/String;", &[])?
                    .l()?
                    .is_null())
            })?;
            if missing {
                return Ok(false);
            }
        }
        Ok(true)
    }
    fn getMissingSequencesIfSubset(&self, env: &mut JNIEnv, dict: &JObject) -> HtsResult<String> {
        let common: HashSet<_> = get_sequences(env, self.queryDictionary.as_obj())?
            .into_iter()
            .map(|(k, _)| k)
            .collect();
        let missing: Vec<_> = get_sequences(env, dict)?
            .into_iter()
            .map(|(k, _)| k)
            .filter(|k| !common.contains(k))
            .collect();
        Ok(format!("[{}]", missing.join(", ")))
    }
    fn evaluateCompatibilityWithMD5Table(
        &self,
        env: &mut JNIEnv,
        pair: &ReferencePair,
    ) -> HtsResult<CompatibilityRecord> {
        let status = pair.getAnalysis();
        let (label, summary) = if status.contains(&Status::EXACT_MATCH) {
            (
                "COMPATIBLE",
                "The sequence dictionaries exactly match".to_owned(),
            )
        } else if status.len() == 1 && status.contains(&Status::SUBSET) {
            let mut src = None;
            for (r, d) in &self.dictionaries {
                if r.equals(env, pair.getRef2())? {
                    src = Some(d);
                    break;
                }
            }
            let missing = self.getMissingSequencesIfSubset(
                env,
                src.expect("pair references belong to this table").as_obj(),
            )?;
            ("COMPATIBLE_SUBSET",format!("The sequence dictionary in {} is a subset of the {} reference sequence dictionary. Missing sequence(s): {missing}",pair.getRef1AsString(),pair.getRef2AsString()))
        } else {
            let list = status
                .iter()
                .map(|s| format!("{s:?}"))
                .collect::<Vec<_>>()
                .join(", ");
            ("NOT_COMPATIBLE",format!("Status: [{list}]. Run CompareReferences tool for more information on reference differences."))
        };
        Ok(CompatibilityRecord {
            reference: pair.getRef2AsString().to_owned(),
            compatibilityStatus: label,
            summary,
        })
    }
    fn evaluateCompatibilityWithoutMD5(
        &self,
        env: &mut JNIEnv,
        reference: &Reference,
        dict: &JObject,
    ) -> HtsResult<CompatibilityRecord> {
        let status = compareDictionaries(
            &get_sequences(env, dict)?,
            &get_sequences(env, self.queryDictionary.as_obj())?,
            false,
        );
        let (label,summary)=match status {
            SequenceDictionaryCompatibility::IDENTICAL=>("COMPATIBLE","All sequence names and lengths match in the sequence dictionaries. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.".into()),
            SequenceDictionaryCompatibility::SUPERSET=>("COMPATIBLE_SUBSET",format!("All sequence names and lengths present in the sequence dictionaries match, but {} is a subset of {}. Missing sequence(s): {}. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.",self.queryDictionaryPath.name, reference.name, self.getMissingSequencesIfSubset(env,dict)?)),
            other=>("NOT_COMPATIBLE",format!("Status: {other:?}. Run CompareReferences tool for more information on reference differences.")),
        };
        Ok(CompatibilityRecord {
            reference: reference.name.clone(),
            compatibilityStatus: label,
            summary,
        })
    }
    fn traverse(&self, env: &mut JNIEnv, opts: &Options) -> HtsResult<()> {
        let mut rows = Vec::new();
        if self.md5sPresent {
            let mut table = ReferenceSequenceTable::new(
                self.dictionaries.clone(),
                MD5CalculationMode::USE_DICT,
            );
            table.build(env)?;
            for pair in table.compareAgainstKeyReference(env, &self.queryDictionaryPath)? {
                rows.push(self.evaluateCompatibilityWithMD5Table(env, &pair)?);
            }
        } else {
            let border = "*".repeat(120);
            for msg in [&border,"* Comparison lacking MD5. All comparisons based on sequence name and length, which could hide mismatching references.  *",&border]{
                crate::logging_utils::log(env,OWNER,"warn",msg)?;
            }
            for (r, d) in &self.dictionaries {
                if !env
                    .call_method(
                        d.as_obj(),
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[self.queryDictionary.as_obj().into()],
                    )?
                    .z()?
                {
                    rows.push(self.evaluateCompatibilityWithoutMD5(env, r, d.as_obj())?);
                }
            }
        }
        self.writeOutput(env, &rows, opts)
    }
    fn writeOutput(
        &self,
        env: &mut JNIEnv,
        rows: &[CompatibilityRecord],
        opts: &Options,
    ) -> HtsResult<()> {
        let result = (|| -> HtsResult<()> {
            let mut writer = if let Some(out) = &opts.output {
                let path = crate::gatk_path::toPath(env, out.as_obj())?;
                TableWriter::new(env, &path)?
            } else {
                let stdout = env
                    .get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?
                    .l()?;
                let output = env.new_object(
                    "java/io/OutputStreamWriter",
                    "(Ljava/io/OutputStream;)V",
                    &[(&stdout).into()],
                )?;
                TableWriter::fromWriter(env, &output)?
            };
            writer.writeComment(
                env,
                &format!("Current Reference: {}", self.queryDictionaryPath.name),
            )?;
            writer.writeHeaderIfApplies(env, COLUMNS)?;
            let content = (|| -> HtsResult<()> {
                for r in rows {
                    writer.writeRecord(env, COLUMNS, |_, line| {
                        line.set("Reference", r.reference.clone())?;
                        line.set("Compatibility", r.compatibilityStatus.into())?;
                        line.set("Summary", r.summary.clone())
                    })?;
                }
                Ok(())
            })();
            let close = writer.close(env, COLUMNS);
            content.and(close)
        })();
        if let Err(e) = result {
            if let Some(cause) = exception_if(env, "java/io/IOException")? {
                let out = opts.output.as_ref().expect("file output failed");
                return Err(Failure(2,format!("Couldn't write file {} because Failed to write output table. with exception {}",text(env,out.as_obj(),"toString")?,text(env,&cause,"getMessage")?)));
            }
            return Err(e);
        }
        Ok(())
    }
}
fn execute<'j>(env: &mut JNIEnv<'j>, opts: &Options) -> HtsResult<()> {
    program::toolInfo(env, OWNER, "Initializing engine")?;
    let mut engine = None;
    let result = (|| {
        engine = GATKTool::onStartupWithOptionalReads(
            env,
            &opts.engine,
            &opts.engine.referenceArguments,
        )?;
        let mut meter = GATKTool::initializeProgressMeter(
            opts.engine.seconds_between_updates.unwrap_or(10.0),
            "records",
        )?;
        program::toolInfo(env, OWNER, "Done initializing engine")?;
        let tool = CheckReferenceCompatibility::initializeSequenceDictionaryForInput(
            env,
            opts,
            engine.as_ref(),
        )?;
        meter.start(env)?;
        tool.traverse(env, opts)?;
        meter.stop(env)
    })()
    .map_err(|e| program::commandLineException(env, e));
    let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
    let closed = engine.map_or(Ok(()), |e| e.close(env));
    result.and(shutdown).and(closed)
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
        .filter(|a| {
            !matches!(
                a.name,
                "input" | "output" | "disable-sequence-dictionary-validation"
            )
        })
        .filter(|a| match a.cardinality {
            Cardinality::ReadFilter(ref f) => f.owner.is_none_or(|name| discovered.contains(&name)),
            _ => true,
        })
        .collect::<Vec<_>>();
    fields.extend_from_slice(FIELDS);
    let usage = |env: &mut JNIEnv, enabled: Option<&[String]>| -> HtsResult<String> {
        Ok(format!(
            "\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n{}",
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
        Err(e) if e.0 == 1 => {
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
    let warning=format!("\n\n\x1b[1m\x1b[31m   {edge}\n\n   Warning: {TOOL} is an EXPERIMENTAL tool and should not be used for production\n\n   {edge}\x1b[0m\n\n");
    crate::logging_utils::log(env, OWNER, "warn", &warning)?;
    let result = execute(env, &opts).map_err(|e| program::commandLineException(env, e));
    let done = if opts.engine.quiet {
        Ok(())
    } else {
        program::printCompletion(env, OWNER, &start)
    };
    result.and(done)
}

pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|code| code.try_into().ok())
                .unwrap_or(1),
        ),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    program::run_command_in_jvm(env, args, false, instanceMain).unwrap_or_else(
        |crate::reference_types::DetailedFailure(code, msg, _)| {
            eprintln!("{msg}");
            ExitCode::from(code)
        },
    )
}
