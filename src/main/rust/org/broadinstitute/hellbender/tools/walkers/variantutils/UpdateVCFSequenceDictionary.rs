//! GATK UpdateVCFSequenceDictionary over original HTSJDK variant records and writers.
use std::process::ExitCode;
#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("UpdateVCFSequenceDictionary", args, crate::update_vcf_sequence_dictionary_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("UpdateVCFSequenceDictionary")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|x| x.try_into().ok()).unwrap_or(1)),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use crate::{
        command_line_program, feature_data_source,
        gatk_tool::{self, WriterArguments},
        interval_argument_collection::IntervalArgumentCollection,
        interval_filtering_vcf_writer::Mode,
        reference_types::{dictionary, get_sequences, pending, text, Failure, HtsResult},
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::process::ExitCode;
    const TOOL: &str = "UpdateVCFSequenceDictionary";
    const OWNER: &str =
        "org.broadinstitute.hellbender.tools.walkers.variantutils.UpdateVCFSequenceDictionary";
    const DICTIONARY_ARGUMENT_NAME: &str = "source-dictionary";
    const REPLACE_ARGUMENT_NAME: &str = "replace";
    const HEADER: &str = "htsjdk/variant/vcf/VCFHeader";
    const RECORD: &str = "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;";

    // The extractor's Java frames and its causes are supplied by HTSJDK. These
    // four entry points identify the active GATK callers after crossing JNI.
    enum DictionaryCaller {
        Intervals,
        Validation,
        TraversalStart,
        Writer,
    }
    impl DictionaryCaller {
        fn diagnostic(&self, env: &mut JNIEnv, error: jni::errors::Error) -> Failure {
            crate::java_stack_trace::diagnostic(env, error.into(), &self.frames(208))
        }
        fn frames(&self, line: i32) -> Vec<crate::java_stack_trace::Site> {
            use crate::java_stack_trace::Site;
            const TOOL_FILE: &str = "UpdateVCFSequenceDictionary.java";
            const GATK: &str = "org.broadinstitute.hellbender.engine.GATKTool";
            const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
            const MAIN: &str = "org.broadinstitute.hellbender.Main";
            let mut frames = vec![Site::new(
                OWNER,
                "getBestAvailableSequenceDictionary",
                TOOL_FILE,
                line,
            )];
            match self {
                Self::Intervals | Self::Validation => {
                    let interval = matches!(self, Self::Intervals);
                    frames.extend([
                        Site::new(
                            GATK,
                            if interval {
                                "initializeIntervals"
                            } else {
                                "validateSequenceDictionaries"
                            },
                            "GATKTool.java",
                            if interval { 533 } else { 822 },
                        ),
                        Site::new(
                            GATK,
                            "onStartup",
                            "GATKTool.java",
                            if interval { 744 } else { 747 },
                        ),
                        Site::new(
                            "org.broadinstitute.hellbender.engine.VariantWalker",
                            "onStartup",
                            "VariantWalker.java",
                            45,
                        ),
                        Site::new(PROGRAM, "runTool", "CommandLineProgram.java", 148),
                    ]);
                }
                Self::TraversalStart | Self::Writer => {
                    if matches!(self, Self::Writer) {
                        frames.push(Site::new(GATK, "createVCFWriter", "GATKTool.java", 916));
                    }
                    frames.extend([
                        Site::new(
                            OWNER,
                            "onTraversalStart",
                            TOOL_FILE,
                            if matches!(self, Self::Writer) {
                                137
                            } else {
                                114
                            },
                        ),
                        Site::new(GATK, "doWork", "GATKTool.java", 1124),
                        Site::new(PROGRAM, "runTool", "CommandLineProgram.java", 150),
                    ]);
                }
            }
            frames.extend([
                Site::new(
                    PROGRAM,
                    "instanceMainPostParseArgs",
                    "CommandLineProgram.java",
                    203,
                ),
                Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 222),
                Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
                Site::new(MAIN, "mainEntry", "Main.java", 209),
                Site::new(MAIN, "main", "Main.java", 306),
            ]);
            frames
        }
    }
    struct UpdateVCFSequenceDictionary<'a> {
        outFile: Option<GlobalRef>,
        dictionarySource: Option<GlobalRef>,
        replace: bool,
        vcfWriter: Option<Box<dyn VariantContextWriter>>,
        sourceDictionary: Option<GlobalRef>,
        master: Option<GlobalRef>,
        reference: Option<GlobalRef>,
        reads: Option<(GlobalRef, bool)>,
        referenceName: Option<&'a str>,
        settings: WriterArguments,
        intervals: &'a IntervalArgumentCollection,
        mode: Mode,
        validate: bool,
        command: String,
        drivingName: String,
        progress: crate::progress_meter::ProgressMeter,
    }
    impl UpdateVCFSequenceDictionary<'_> {
        fn dictionaryHasMissingLengths(
            env: &mut JNIEnv,
            resultDictionary: &JObject,
        ) -> HtsResult<bool> {
            let n = env.call_method(resultDictionary, "size", "()I", &[])?.i()?;
            for i in 0..n {
                let record = env
                    .call_method(
                        resultDictionary,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[i.into()],
                    )?
                    .l()?;
                let record = env.auto_local(record);
                if env
                    .call_method(&record, "getSequenceLength", "()I", &[])?
                    .i()?
                    == 0
                {
                    return Ok(true);
                }
            }
            Ok(false)
        }
        fn getBestAvailableSequenceDictionary(
            &self,
            env: &mut JNIEnv,
            caller: DictionaryCaller,
        ) -> HtsResult<GlobalRef> {
            let resultDictionary = if let Some(source) = &self.dictionarySource {
                if self.master.is_some() {
                    return Err(Failure(1,format!("Only one of sequence-dictionary or {DICTIONARY_ARGUMENT_NAME} may be specified on the command line")).with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException",&caller.frames(204)));
                }
                let path = crate::gatk_path::toPath(env, source.as_obj())?;
                let dict = env
                    .call_static_method(
                        "htsjdk/variant/utils/SAMSequenceDictionaryExtractor",
                        "extractDictionary",
                        "(Ljava/nio/file/Path;)Lhtsjdk/samtools/SAMSequenceDictionary;",
                        &[(&path).into()],
                    )
                    .map_err(|error| caller.diagnostic(env, error))?
                    .l()?;
                if dict.is_null() || env.call_method(&dict, "isEmpty", "()Z", &[])?.z()? {
                    return Err(Failure(1,format!("Illegal argument value: The specified dictionary source has an empty or invalid sequence dictionary: {}",text(env,source.as_obj(),"toString")?)).with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",&caller.frames(211)));
                }
                env.new_global_ref(dict)?
            } else if let Some(master) = &self.master {
                crate::logging_utils::log(
                    env,
                    OWNER,
                    "warn",
                    "Using the dictionary supplied via the sequence-dictionary argument",
                )?;
                master.clone()
            } else if let Some(reference) = &self.reference {
                reference.clone()
            } else {
                return Err(Failure(1,format!("Argument {DICTIONARY_ARGUMENT_NAME} was missing: A dictionary source file or reference file must be provided")).with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument",&caller.frames(199)));
            };
            if self.validate && Self::dictionaryHasMissingLengths(env, resultDictionary.as_obj())? {
                let Some(source) = &self.dictionarySource else {
                    return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()\" because \"this.dictionarySource\" is null".into()));
                };
                let raw = text(env, source.as_obj(), "getRawInputString")?;
                let missing = get_sequences(env, resultDictionary.as_obj())?
                    .into_iter()
                    .filter(|(_, n)| *n == 0)
                    .take(20)
                    .map(|(name, _)| name)
                    .collect::<Vec<_>>()
                    .join(",");
                return Err(Failure(2,format!("GATK SequenceDictionaryValidation requires all contigs in the dictionary to have lengths associated with them.  \nOne or more contigs in the dictionary from {raw} are missing contig lengths.\nThe following contigs are missing lengths: {missing}")).with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$SequenceDictionaryIsMissingContigLengths",&caller.frames(221)));
            }
            Ok(resultDictionary)
        }
        fn variantError(
            env: &mut JNIEnv,
            vc: &JObject,
            line: i32,
            message: String,
        ) -> HtsResult<Failure> {
            use crate::java_stack_trace::Site;
            let mut error = Failure(1, message);
            if !crate::main_program::printStackTraceOnUserExceptions(env)? {
                return Ok(error);
            }
            let mut frames = vec![
                Site::new(OWNER, "apply", "UpdateVCFSequenceDictionary.java", line),
                Site::new(
                    "org.broadinstitute.hellbender.engine.VariantWalker",
                    "lambda$traverse$0",
                    "VariantWalker.java",
                    104,
                ),
            ];
            error = error.with_java_trace(
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
                &frames,
            );
            let mut trace = Failure(1, error.2.take().expect("rendered"));
            for frame in crate::variant_walker_base::traversalStreamFrames(env, vc)? {
                trace.1.push_str("\n\tat ");
                trace.1.push_str(&frame);
            }
            frames = DictionaryCaller::TraversalStart.frames(line);
            frames.drain(..2);
            frames[0].line = 1126;
            trace = Site::new(
                "org.broadinstitute.hellbender.engine.VariantWalker",
                "traverse",
                "VariantWalker.java",
                102,
            )
            .native(trace);
            for site in frames {
                trace = site.native(trace);
            }
            error.2 = Some(trace.1);
            Ok(error)
        }
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut writer) = self.vcfWriter.take() {
                writer.close(env)?
            }
            Ok(())
        }
    }
    impl VariantWalker for UpdateVCFSequenceDictionary<'_> {
        fn genomicsDBOptions(&self) -> Option<feature_data_source::GenomicsDBOptions<'_>> {
            Some(feature_data_source::GenomicsDBOptions {
                reference: self.referenceName,
                ..Default::default()
            })
        }
        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
        }
        fn needsTraversalDictionary(&self) -> bool {
            true
        }
        fn bestAvailableDictionary(
            &mut self,
            env: &mut JNIEnv,
            for_intervals: bool,
        ) -> HtsResult<Option<GlobalRef>> {
            Ok(Some(self.getBestAvailableSequenceDictionary(
                env,
                if for_intervals {
                    DictionaryCaller::Intervals
                } else {
                    DictionaryCaller::Validation
                },
            )?))
        }
        fn onTraversalStart(&mut self, env: &mut JNIEnv, inputHeader: &JObject) -> HtsResult<()> {
            if self.mode != Mode::Anywhere && !self.intervals.intervalsSpecified() {
                return Err(crate::gatk_tool::missingOutputFilteringIntervals());
            }
            command_line_program::toolInfo(env, OWNER, "Done initializing engine")?;
            let outputHeader = if inputHeader.is_null() {
                env.new_object(HEADER, "()V", &[])?
            } else {
                let lines = env
                    .call_method(
                        inputHeader,
                        "getMetaDataInInputOrder",
                        "()Ljava/util/Set;",
                        &[],
                    )?
                    .l()?;
                let samples = env
                    .call_method(inputHeader, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                    .l()?;
                env.new_object(
                    HEADER,
                    "(Ljava/util/Set;Ljava/util/List;)V",
                    &[(&lines).into(), (&samples).into()],
                )?
            };
            if self.settings.addOutputVCFCommandLine {
                let lines =
                    gatk_tool::getDefaultToolVCFHeaderLines(env, true, TOOL, &self.command)?;
                let it = env
                    .call_method(lines, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
                    let line = env
                        .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    env.call_method(
                        &outputHeader,
                        "addMetaDataLine",
                        "(Lhtsjdk/variant/vcf/VCFHeaderLine;)V",
                        &[(&line).into()],
                    )?;
                }
            }
            let source =
                self.getBestAvailableSequenceDictionary(env, DictionaryCaller::TraversalStart)?;
            self.sourceDictionary = Some(source.clone());
            if !self.replace && !inputHeader.is_null() {
                let old = dictionary(env, inputHeader)?;
                if !old.is_null() && !env.call_method(old, "isEmpty", "()Z", &[])?.z()? {
                    return Err(Failure(1,format!("Illegal argument value: The input variant file {} already contains a sequence dictionary. Use {REPLACE_ARGUMENT_NAME} to force the dictionary to be replaced.",self.drivingName)).with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",&{let mut sites=DictionaryCaller::TraversalStart.frames(125);sites.remove(0);sites[0].line=125;sites}));
                }
            }
            env.call_method(
                &outputHeader,
                "setSequenceDictionary",
                "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                &[source.as_obj().into()],
            )?;
            let Some(output) = &self.outFile else {
                return Err(gatk_tool::nullVCFWriterPath(crate::java_stack_trace::Site::new(
                    OWNER,"onTraversalStart","UpdateVCFSequenceDictionary.java",137
                )));
            };
            let out = crate::gatk_path::toPath(env, output.as_obj())?;
            let writer_source =
                self.getBestAvailableSequenceDictionary(env, DictionaryCaller::Writer)?;
            self.vcfWriter = Some(gatk_tool::createVCFWriter(
                env,
                OWNER,
                &out,
                writer_source.as_obj(),
                &self.settings,
                self.intervals,
                self.mode,
            )?);
            self.vcfWriter
                .as_mut()
                .expect("initialized")
                .writeHeader(env, &outputHeader)?;
            self.progress.start(env)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            let dict = self
                .sourceDictionary
                .as_ref()
                .expect("traversal started")
                .as_obj();
            let contig = env
                .call_method(vc, "getContig", "()Ljava/lang/String;", &[])?
                .l()?;
            let rec = env
                .call_method(dict, "getSequence", RECORD, &[(&contig).into()])?
                .l()?;
            if rec.is_null() {
                let message=format!("Illegal argument value: The input variant file contains a variant (ID: \"{}\") with a reference to a sequence (\"{}\") that is not present in the provided dictionary",text(env,vc,"getID")?,text(env,&contig,"toString")?);
                return Err(Self::variantError(env, vc, 147, message)?);
            }
            let end = env.call_method(vc, "getEnd", "()I", &[])?.i()?;
            let length = env
                .call_method(&rec, "getSequenceLength", "()I", &[])?
                .i()?;
            if end > length {
                let message=format!("Illegal argument value: The input variant file contains a variant (ID: \"{}\") with a reference to a sequence (\"{}\") that ends at a position ({end}) that exceeds the length of that sequence ({length}) in the provided dictionary",text(env,vc,"getID")?,text(env,&contig,"toString")?);
                return Err(Self::variantError(env, vc, 156, message)?);
            }
            self.vcfWriter
                .as_mut()
                .expect("traversal started")
                .add(env, vc)?;
            self.progress.update(env, |_| {
                Ok(Some((loc.getContig().to_owned(), loc.getStart())))
            })
        }
    }

    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        use crate::variant_walker_base::writer_arguments::{self, field, WriterTraversal};
        let specific = &[
            field("output", "O", "GATKPath", false, None, None),
            field("source-dictionary", "", "GATKPath", false, None, None),
            field("replace", "", "Boolean", false, Some("false"), None),
        ];
        writer_arguments::run(env, args, conditional, TOOL, OWNER, specific, |env, ctx| {
            let WriterTraversal {
                options,
                parsed,
                reads,
                master,
                reference_dictionary: dict,
                settings,
                progress,
                command,
                mode,
            } = ctx;
            let mut tool = UpdateVCFSequenceDictionary {
                outFile: parsed.path(env, "output")?,
                dictionarySource: parsed.path(env, DICTIONARY_ARGUMENT_NAME)?,
                replace: parsed.boolean(REPLACE_ARGUMENT_NAME, false),
                sourceDictionary: None,
                vcfWriter: None,
                reads,
                master,
                reference: if dict.is_null() {
                    None
                } else {
                    Some(env.new_global_ref(dict)?)
                },
                referenceName: options.reference.as_deref(),
                settings,
                intervals: &options.intervals,
                mode,
                validate: !options.disable_validation,
                command,
                drivingName: crate::variant_walker::DRIVING_VARIANT_FILE.into(),
                progress,
            };
            let result = feature_data_source::iterator_with_reference(
                env,
                options.input()?,
                &options.intervals,
                &mut tool,
                dict,
                options.disable_validation,
            )
            .and_then(|_| tool.progress.stop(env))
            .map_err(|e| pending(env, e));
            result.and(tool.closeTool(env))
        })
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                let mut failure = pending(env, err);
                let code = failure.0;
                let message = std::mem::take(&mut failure.1);
                let message = if code == 3 {
                    message
                        .strip_prefix("Java exception was thrown: ")
                        .map(str::to_owned)
                        .unwrap_or(message)
                } else {
                    message
                };
                failure.1 = message;
                crate::command_line_program::report(env, TOOL, failure, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
