//! Compare a BAM/CRAM or VCF dictionary against one or more reference FASTAs.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
#[cfg(feature = "htsjdk-jni")]
use std::{collections::HashSet, process::ExitCode};

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
const TOOL: &str = "CheckReferenceCompatibility";
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
use crate::sequence_dictionary_validation_argument_collection::NoValidationCollection;

// This tool compares dictionaries which need not agree on startup.
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
fn getSequenceDictionaryValidationArgumentCollection() -> NoValidationCollection {
    NoValidationCollection
}

#[cfg(feature = "htsjdk-jni")]
const OWNER: &str = "org.broadinstitute.hellbender.tools.reference.CheckReferenceCompatibility";
#[cfg(feature = "htsjdk-jni")]
const SUMMARY:&str="Check a BAM/VCF for compatibility against specified references and output a tab-delimited table detailing the compatibility status and relevant information about the status.";
#[cfg(feature = "htsjdk-jni")]
const COLUMNS: &[&str] = &["Reference", "Compatibility", "Summary"];
#[cfg(feature = "htsjdk-jni")]
const FIELDS:&[Argument]=&[
    Argument{name:"references-to-compare",short:"refcomp",kind:"GATKPath",cardinality:Cardinality::ManyRequired,doc:"Reference sequence file(s) to compare."},
    Argument{name:"variant",short:"V",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"A VCF file containing variants"},
    Argument{name:"output",short:"O",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"If specified, output reference sequence table in TSV format to this file. Otherwise print it to stdout."},
    Argument{name:"input",short:"I",kind:"GATKPath",cardinality:Cardinality::ManyOptional,doc:"BAM/SAM/CRAM file containing reads"},
];
#[cfg(feature = "htsjdk-jni")]
struct Options {
    references: Vec<GlobalRef>,
    vcfPath: Option<GlobalRef>,
    output: Option<GlobalRef>,
    engine: EngineOptions,
}
#[cfg(feature = "htsjdk-jni")]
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
        use crate::sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection;
        engine
            .sequence_dictionary_validation_arguments
            .disableSequenceDictionaryValidation =
            !getSequenceDictionaryValidationArgumentCollection().performSequenceDictionaryValidation();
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
#[cfg(feature = "htsjdk-jni")]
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

impl CompatibilityRecord {
    fn new(reference: String, compatibilityStatus: &'static str, summary: String) -> Self {
        Self { reference, compatibilityStatus, summary }
    }

    fn getRefAsString(&self) -> &str {
        &self.reference
    }

    fn getCompatibilityStatus(&self) -> &'static str {
        self.compatibilityStatus
    }

    fn getSummary(&self) -> &str {
        &self.summary
    }
}
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
        Ok(CompatibilityRecord::new(pair.getRef2AsString().to_owned(), label, summary))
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
        Ok(CompatibilityRecord::new(reference.name.clone(), label, summary))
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
                        line.set("Reference", r.getRefAsString().to_owned())?;
                        line.set("Compatibility", r.getCompatibilityStatus().into())?;
                        line.set("Summary", r.getSummary().to_owned())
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    if raw
        .iter()
        .any(|v| matches!(v.as_str(), "-version" | "--version"))
    {
        crate::main_program::print_version_to_system_out(env)?;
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
            eprintln!("Version:{}", crate::runtime_utils::getVersion(env)?);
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
    program::warnOnToolStatus(env, OWNER, TOOL, program::ToolStatus::Experimental)?;
    let result = execute(env, &opts).map_err(|e| program::commandLineException(env, e));
    let done = if opts.engine.quiet {
        Ok(())
    } else {
        program::printCompletion(env, OWNER, &start)
    };
    result.and(done)
}

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    program::run_command_in_jvm(env, args, false, instanceMain).unwrap_or_else(
        |crate::reference_types::DetailedFailure(code, msg, _)| {
            eprintln!("{msg}");
            ExitCode::from(code)
        },
    )
}

#[cfg(feature = "jvm-free")]
pub use native::run_os;

#[cfg(feature = "jvm-free")]
mod native {
    use super::CompatibilityRecord;
    use crate::{
        compare_references::column,
        failure::{Failure, HtsResult},
        gatk_annotation_plugin_native::warning,
        gatk_tool_native::{load_master_for_reads, sequences},
        main_program::ToolUsage,
        queryname_sam::{exception, run_cli_with_usage, scalarGATKPath},
        required_interval_argument_collection::ReadIntervalOptions,
        read_walker_native::ReadsPathDataSource,
        reference_context_native::ReferenceContext,
        reference_pair::{ReferencePair, Status},
        reference_sequence_table::{
            Dictionaries, MD5CalculationMode, Reference, ReferenceSequenceTable,
        },
        sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
        variant_walker::native::{open, user},
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::SAMSequenceDictionary,
    };
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, ParsedArguments,
    };
    use std::{
        collections::HashSet,
        ffi::OsStr,
        fs::File,
        io::{self, BufWriter, Write},
        path::{Path, PathBuf},
        process::ExitCode,
    };

    fn path(raw: &str) -> HtsResult<PathBuf> {
        let spec = HtsPath::new(raw).map_err(user)?;
        Ok(spec.toPath().map_err(user)?.to_owned())
    }
    fn reference(raw: &str) -> HtsResult<Reference> {
        reference_path(path(raw)?)
    }
    fn reference_path(path: PathBuf) -> HtsResult<Reference> {
        let name = path
            .file_name()
            .and_then(OsStr::to_str)
            .ok_or("Missing reference filename")?
            .to_owned();
        Ok(Reference { path, name })
    }

    // GATKPath.equals includes the logical name and the attributes as a map.
    // Barclay has already rejected empty components and duplicate attribute keys.
    fn sameTag(a: Option<&str>, b: Option<&str>) -> bool {
        if a == b {
            return true;
        }
        let (Some(a), Some(b)) = (a, b) else { return false };
        let (mut a, mut b) = (a.split(','), b.split(','));
        a.next() == b.next()
            && a.clone().count() == b.clone().count()
            && a.all(|pair| b.clone().any(|other| pair == other))
    }

    struct CheckReferenceCompatibilityTableWriter<W: Write>(BufWriter<W>);

    impl CheckReferenceCompatibilityTableWriter<File> {
        fn new(path: &Path) -> io::Result<Self> {
            File::create(path).map(Self::fromWriter)
        }
    }

    impl<W: Write> CheckReferenceCompatibilityTableWriter<W> {
        fn fromWriter(writer: W) -> Self {
            Self(BufWriter::new(writer))
        }

        fn composeLine(&mut self, record: &CompatibilityRecord) -> io::Result<()> {
            column(&mut self.0, record.getRefAsString())?;
            write!(self.0, "\t{}\t", record.getCompatibilityStatus())?;
            column(&mut self.0, record.getSummary())?;
            writeln!(self.0)
        }

        fn write(mut self, name: &str, records: &[CompatibilityRecord]) -> io::Result<()> {
            writeln!(self.0, "#Current Reference: {name}")?;
            writeln!(self.0, "Reference\tCompatibility\tSummary")?;
            for record in records {
                self.composeLine(record)?;
            }
            self.0.flush()
        }
    }

    struct CheckReferenceCompatibility {
        dictionaries: Dictionaries,
        md5sPresent: bool,
    }
    impl CheckReferenceCompatibility {
        fn dictionaryHasMD5s(dict: &SAMSequenceDictionary) -> bool {
            dict.getSequences().iter().all(|s| s.getMd5().is_some())
        }
        fn onTraversalStart(
            args: &ParsedArguments<'_>, options: ReadIntervalOptions,
        ) -> HtsResult<Self> {
            let super::NoValidationCollection = super::getSequenceDictionaryValidationArgumentCollection();
            let master = load_master_for_reads(args)?;
            let reference_arg = scalarGATKPath(args, "reference").map(path).transpose()?;
            let ref_path = reference_arg.as_deref();
            let supplied_reference = ref_path.map(ReferenceContext::new).transpose()?;
            // GATKTool.onStartup opens all readers and resolves intervals
            // before this tool checks the number of inputs. Only sequence
            // dictionary compatibility checks are disabled here.
            let reads = if args.values("input").is_empty() {
                None
            } else {
                Some(ReadsPathDataSource::new(args, ref_path)?)
            };
            let validate_intervals = |reads: Option<&SAMSequenceDictionary>| -> HtsResult<()> {
                if args.values("intervals").is_empty()
                    && args.values("exclude-intervals").is_empty()
                {
                    return Ok(());
                }
                // GATKTool initializes intervals before this tool opens its independent
                // VCF and -refcomp dictionaries. They cannot supply traversal bounds.
                let dictionary = match (master.as_ref(), supplied_reference.as_ref()) {
                    (Some(dict), _) => dict,
                    (_, Some(ctx)) => ctx.getSequenceDictionary()?,
                    _ => reads.ok_or_else(||user("We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."))?,
                };
                options.resolve(args, dictionary).inspect_err(|err| {
                    ToolUsage::CheckReferenceCompatibility.print_read_interval_error_usage(args, err)
                })?;
                Ok(())
            };
            validate_intervals(reads.as_ref().map(|r| r.getHeader().getSequenceDictionary()))?;
            Self::initializeSequenceDictionaryForInput(args, reads, supplied_reference)
        }

        fn initializeSequenceDictionaryForInput(
            args: &ParsedArguments<'_>,
            reads: Option<ReadsPathDataSource<'_>>,
            supplied_reference: Option<ReferenceContext>,
        ) -> HtsResult<Self> {
            let variant = scalarGATKPath(args, "variant");
            let has_input = reads.is_some() || variant.is_some();
            let mut dictionaries = Dictionaries::new();
            if let Some(mut reads) = reads {
                if variant.is_some() {
                    return Err(user(
                        "Bad input: Both BAM and VCF specified. Tool analyzes one input at a time.",
                    ));
                }
                let input = reads.singleSource().ok_or_else(||
                    user("Bad input: Tool analyzes one reads input at a time.")
                )?;
                let spec = reference_path(input.toPath().map_err(user)?.to_owned())?;
                let dict = reads.getHeader().getSequenceDictionary().clone();
                reads.close()?;
                dictionaries.push((spec, dict));
            } else if let Some(raw) = variant {
                let spec = reference(raw)?;
                let mut reader = match open(spec.path.to_str().ok_or("Invalid VCF path")?, false) {
                    Ok(reader) => reader,
                    Err(e) => {
                        // Preserve FeatureManager's codec-selection error on non-variant
                        // input, without another header read on the successful path.
                        if spec.path.is_file() {
                            let file = HtsPath::new(raw).map_err(user)?;
                            crate::feature_manager_native::getCodecForFile(file.getURIString())?;
                        }
                        return Err(e);
                    }
                };
                let dict = reader.getHeader().getSequenceDictionary().map_err(user)?;
                reader.close().map_err(user)?;
                let dict=dict.ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null"))?;
                dictionaries.push((spec, dict));
            }
            if let Some(ctx) = supplied_reference {
                ctx.close()?;
            }
            let md5sPresent = dictionaries
                .first()
                .is_some_and(|(_, q)| Self::dictionaryHasMD5s(q));
            let refs = args.values("references-to-compare");
            let tags = args.tags("references-to-compare");
            let first_reference = dictionaries.len();
            let mut keys = Vec::new();
            for (i, raw) in refs.iter().enumerate() {
                let key = HtsPath::new(raw).map_err(user)?;
                let spec = reference_path(key.toPath().map_err(user)?.to_owned())?;
                let ctx = ReferenceContext::new(&spec.path)?;
                let dict = ctx.getSequenceDictionary()?.clone();
                ctx.close()?;
                // LinkedHashMap replaces a repeated GATKPath in place. Distinct
                // tags of the same URI remain separate, in insertion order.
                if refs.len() > 1 {
                    let tag = tags[i].as_deref();
                    if let Some(at) = keys.iter().position(|(prior, t)| prior == &key && sameTag(*t, tag)) {
                        dictionaries[first_reference + at].1 = dict;
                        continue;
                    }
                    keys.push((key, tag));
                }
                dictionaries.push((spec, dict));
            }
            if !has_input {
                return Err(user("Bad input: No input provided."));
            }
            Ok(Self {
                dictionaries,
                md5sPresent,
            })
        }
        fn getMissingSequencesIfSubset(
            query: &SAMSequenceDictionary,
            dict: &SAMSequenceDictionary,
        ) -> String {
            // Compare actual names, not aliases recognized by getSequence().
            let present: HashSet<_> = query
                .getSequences()
                .iter()
                .filter_map(|s| s.getSequenceName())
                .collect();
            let missing: Vec<_> = dict
                .getSequences()
                .iter()
                .filter_map(|s| s.getSequenceName())
                .filter(|name| !present.contains(name))
                .collect();
            format!("[{}]", missing.join(", "))
        }
        fn evaluateCompatibilityWithMD5Table(
            pair: &ReferencePair,
            query: &SAMSequenceDictionary,
            dict: &SAMSequenceDictionary,
        ) -> HtsResult<CompatibilityRecord> {
            let status = pair.getAnalysis();
            let (label, summary) = if status.contains(&Status::EXACT_MATCH) {
                (
                    "COMPATIBLE",
                    "The sequence dictionaries exactly match".to_owned(),
                )
            } else if status.len() == 1 && status.contains(&Status::SUBSET) {
                let missing = Self::getMissingSequencesIfSubset(query, dict);
                ("COMPATIBLE_SUBSET",format!("The sequence dictionary in {} is a subset of the {} reference sequence dictionary. Missing sequence(s): {missing}",pair.getRef1AsString(),pair.getRef2AsString()))
            } else {
                let list = status
                    .iter()
                    .map(|s| format!("{s:?}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                ("NOT_COMPATIBLE",format!("Status: [{list}]. Run CompareReferences tool for more information on reference differences."))
            };
            Ok(CompatibilityRecord::new(pair.getRef2AsString().to_owned(), label, summary))
        }
        fn evaluateCompatibilityWithoutMD5(
            query: &SAMSequenceDictionary,
            querySequences: &[(String, i32)],
            queryName: &str,
            reference: &Reference,
            dict: &SAMSequenceDictionary,
        ) -> HtsResult<CompatibilityRecord> {
            let status = compareDictionaries(&sequences(dict)?, querySequences, false);
            let (label,summary)=match status {
            SequenceDictionaryCompatibility::IDENTICAL=>("COMPATIBLE","All sequence names and lengths match in the sequence dictionaries. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.".into()),
            SequenceDictionaryCompatibility::SUPERSET=>("COMPATIBLE_SUBSET",format!("All sequence names and lengths present in the sequence dictionaries match, but {} is a subset of {}. Missing sequence(s): {}. Since the MD5s are lacking, we can't confirm there aren't mismatching bases in the references.",queryName, reference.name, Self::getMissingSequencesIfSubset(query,dict))),
            other=>("NOT_COMPATIBLE",format!("Status: {other:?}. Run CompareReferences tool for more information on reference differences.")),
        };
            Ok(CompatibilityRecord::new(reference.name.clone(), label, summary))
        }
        fn traverse(self, args: &ParsedArguments<'_>) -> HtsResult<()> {
            let warn = args.get("verbosity") != Some("ERROR");
            let mut records = Vec::with_capacity(self.dictionaries.len() - 1);
            let name = self.dictionaries[0].0.name.clone();
            if self.md5sPresent {
                let mut table =
                    ReferenceSequenceTable::new(self.dictionaries, MD5CalculationMode::USE_DICT);
                table.build(warn)?;
                let dictionaries = table.referenceDictionaries();
                let (key, query) = &dictionaries[0];
                let pairs = table.compareAgainstKeyReference(key)?;
                for (pair, (_, reference)) in pairs.iter().zip(&dictionaries[1..]) {
                    records.push(Self::evaluateCompatibilityWithMD5Table(
                        pair, query, reference,
                    )?);
                }
            } else {
                if warn {
                    const RULE: &str = "************************************************************************************************************************";
                    warning(super::TOOL, format_args!("{RULE}"));
                    warning(super::TOOL, format_args!("* Comparison lacking MD5. All comparisons based on sequence name and length, which could hide mismatching references.  *"));
                    warning(super::TOOL, format_args!("{RULE}"));
                }
                let query = &self.dictionaries[0].1;
                let names = sequences(query)?;
                for (r, dict) in &self.dictionaries[1..] {
                    if !dict.equals(query) {
                        records.push(Self::evaluateCompatibilityWithoutMD5(
                            query, &names, &name, r, dict,
                        )?);
                    }
                }
            }
            Self::writeOutput(&records, &name, scalarGATKPath(args, "output"))
        }
        fn writeOutput(
            records: &[CompatibilityRecord],
            name: &str,
            output: Option<&str>,
        ) -> HtsResult<()> {
            if let Some(raw) = output {
                let target = path(raw)?;
                CheckReferenceCompatibilityTableWriter::new(&target).and_then(|w|w.write(name, records)).map_err(|e|{
            let detail=if e.kind()==io::ErrorKind::NotFound {target.display().to_string()} else {format!("{}: {}",target.display(),e.to_string().split(" (os error ").next().unwrap_or(""))};
            user(format!("Couldn't write file {raw} because Failed to write output table. with exception {detail}"))
        })
            } else {
                CheckReferenceCompatibilityTableWriter::fromWriter(io::stdout().lock())
                    .write(name, records).map_err(user)
            }
        }
    }
    pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
        let fields = [
            Spec::new("references-to-compare", "refcomp", false, true).required().taggable(),
            Spec::new("variant", "V", false, false).taggable(),
            Spec::new("input", "I", false, true).taggable(),
            Spec::new("reference", "R", false, false).taggable(),
            Spec::new("read-index", "read-index", false, true).taggable(),
            Spec::new("read-validation-stringency", "VS", false, false),
            Spec::new("sequence-dictionary", "", false, false).taggable(),
            Spec::new("disable-bam-index-caching", "DBIC", true, false),
            Spec::new("intervals", "L", false, true).suppress_file_expansion(),
            Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
            Spec::new("interval-padding", "ip", false, false),
            Spec::new("interval-exclusion-padding", "ixp", false, false),
            Spec::new("interval-set-rule", "isr", false, false),
            Spec::new("interval-merging-rule", "imr", false, false),
            Spec::new("output", "O", false, false).taggable(),
            Spec::new("tmp-dir", "", false, false).taggable(),
            Spec::new("QUIET", "", true, false),
            Spec::new("verbosity", "", false, false),
        ];
        run_cli_with_usage(
            args, &fields, crate::gkl_bgzf::Level::Writer,
            Some(ToolUsage::CheckReferenceCompatibility),
            |args| {
                // NamedArgumentDefinition warns during binding, before GATK
                // applies --verbosity or --QUIET. Preserve Barclay's order.
                for message in &args.warnings {
                    warning("NamedArgumentDefinition", format_args!("{message}"));
                }
                let bind = || {
                    if let Some(raw) = args.get("read-validation-stringency")
                        .filter(|v| !matches!(*v, "STRICT" | "LENIENT" | "SILENT" | "null"))
                    {
                        return Err(Failure(1, format!(
                            "Argument read-validation-stringency has a bad value: {raw}. '{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
                        )));
                    }
                    ReadIntervalOptions::bind(args)
                };
                // LogLevel is bound before ValidationStringency, even when
                // -VS occurs first on the command line.
                match args.get("verbosity") {
                    None | Some("null") => bind(),
                    value => crate::command_line_program_native::withVerbosity(value, bind),
                }.inspect_err(|_| ToolUsage::CheckReferenceCompatibility.print_parse_error_usage())
            },
            |args, _, options| {
                if args.get("verbosity") == Some("null") {
                    return Err(Failure(3, "java.lang.NullPointerException".into()));
                }
                if matches!(args.get("verbosity"), None | Some("INFO" | "WARNING" | "DEBUG")) {
                    use crate::tool_status::{warnOnToolStatus, ToolStatus};
                    warnOnToolStatus(super::TOOL, ToolStatus::Experimental);
                }
                CheckReferenceCompatibility::onTraversalStart(args, options)?.traverse(args)
            },
        )
    }
}
