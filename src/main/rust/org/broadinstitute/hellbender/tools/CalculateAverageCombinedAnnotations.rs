//! CalculateAverageCombinedAnnotations from GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("CalculateAverageCombinedAnnotations", args, crate::calculate_average_combined_annotations_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("CalculateAverageCombinedAnnotations")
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
#[allow(non_snake_case)]
mod native {
    use crate::java_stack_trace::Site;
    use std::process::ExitCode;

    use crate::{
        gatk_tool::{createVCFWriter, WriterArguments},
        interval_filtering_vcf_writer::Mode,
        reference_types::{Failure, HtsResult},
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };

    const OWNER: &str = "org.broadinstitute.hellbender.tools.CalculateAverageCombinedAnnotations";
    pub(crate) const ANNOTATION_LIST_LONG_NAME: &str = "summed-annotation-to-divide";
    pub(crate) const ANNOTATION_LIST_SHORT_NAME: &str = "summed-annotation";
    const RAW_GENOTYPE_COUNT_KEY: &str = "RAW_GT_COUNT";

    struct CalculateAverageCombinedAnnotations<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        outputFile: Option<GlobalRef>,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        reference: Option<&'a str>,
        progress: crate::progress_meter::ProgressMeter,
        traversal_started: bool,
        annotations: Vec<String>,
        vcfWriter: Option<Box<dyn crate::sharding_vcf_writer::VariantContextWriter>>,
        dictionary: Option<GlobalRef>,
        options: WriterArguments,
    }

    impl CalculateAverageCombinedAnnotations<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            match self.vcfWriter.as_mut() {
                Some(writer) => writer.close(env),
                None => Err(Failure(3,r#"java.lang.NullPointerException: Cannot invoke "htsjdk.variant.variantcontext.writer.VariantContextWriter.close()" because "this.vcfWriter" is null"#.into())),
            }
        }
    }

    impl VariantWalker for CalculateAverageCombinedAnnotations<'_> {
        fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
            Some(crate::feature_data_source::GenomicsDBOptions{reference:self.reference,..Default::default()})
        }
        fn readDictionary(&self) -> Option<(GlobalRef,bool)> {self.reads.clone()}
        fn masterDictionary(&self) -> Option<GlobalRef> {self.master.clone()}
        fn needsTraversalDictionary(&self) -> bool {
            true
        }

        fn setTraversalDictionary(&mut self, env: &mut JNIEnv, dict: &JObject) -> HtsResult<()> {
            self.dictionary = if dict.is_null() {
                None
            } else {
                Some(env.new_global_ref(dict)?)
            };
            Ok(())
        }

        fn onTraversalStart(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
            self.traversal_started = true;
            let site = Site::new(OWNER, "onTraversalStart","CalculateAverageCombinedAnnotations.java",41);
            let out = match &self.outputFile {
                Some(raw) => crate::gatk_path::toPath(env,raw.as_obj()).map_err(|e|site.propagates(env,e))?,
                None => return Err(crate::gatk_tool::nullVCFWriterPath(site)),
            };
            let null = JObject::null();
            let dict = self
                .dictionary
                .as_ref()
                .map(GlobalRef::as_obj)
                .unwrap_or(&null);
            let writer = createVCFWriter(
                env,
                OWNER,
                &out,
                dict,
                &self.options,
                self.intervals,
                self.userOutputVariantIntervalFilteringMode,
            )
            .map_err(|e|site.propagates(env,e))?;
            let writer = self.vcfWriter.insert(writer);
            if self.annotations.is_empty() {
                return Err(Failure(
                    2,
                    format!("--{ANNOTATION_LIST_LONG_NAME} must be provided."),
                ));
            }
            let floatType = env
                .get_static_field(
                    "htsjdk/variant/vcf/VCFHeaderLineType",
                    "Float",
                    "Lhtsjdk/variant/vcf/VCFHeaderLineType;",
                )?
                .l()?;
            for annot in &self.annotations {
                env.with_local_frame(5, |env| -> HtsResult<()> {
                let key = env.new_string(format!("AVERAGE_{annot}"))?;
                let desc = env.new_string(format!("Average of {annot} annotation across samples. See {annot} header line for more information."))?;
                let line = env.new_object("htsjdk/variant/vcf/VCFInfoHeaderLine", "(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",
                    &[(&key).into(),1.into(),(&floatType).into(),(&desc).into()])?;
                env.call_method(header, "addMetaDataLine", "(Lhtsjdk/variant/vcf/VCFHeaderLine;)V", &[(&line).into()])?;
                Ok(())
            })?;
            }
            writer.writeHeader(env, header)?;
            self.progress.start(env)
        }

        fn apply(
            &mut self,
            env: &mut JNIEnv,
            variant: &JObject,
            location: &SimpleInterval,
        ) -> HtsResult<()> {
            let key = env.new_string(RAW_GENOTYPE_COUNT_KEY)?;
            if !env
                .call_method(
                    variant,
                    "hasAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()],
                )?
                .z()?
            {
                let contig = env
                    .call_method(variant, "getContig", "()Ljava/lang/String;", &[])?
                    .l()?;
                let start = env.call_method(variant, "getStart", "()I", &[])?.i()?;
                let boxed = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[start.into()],
                    )?
                    .l()?;
                let message = crate::logging_utils::format(
                    env,
                    "Need annotation %s at site %s:%d",
                    &[&key, &contig, &boxed],
                )?;
                return Err(Failure(2, message));
            }
            let empty = env.new_string("")?;
            let genotypeCounts = env
                .call_method(
                    variant,
                    "getAttributeAsStringList",
                    "(Ljava/lang/String;Ljava/lang/String;)Ljava/util/List;",
                    &[(&key).into(), (&empty).into()],
                )?
                .l()?;
            let mut count = |index: i32| -> HtsResult<f64> {
                let value = env
                    .call_method(
                        &genotypeCounts,
                        "get",
                        "(I)Ljava/lang/Object;",
                        &[index.into()],
                    )?
                    .l()?;
                Ok(env
                    .call_static_method(
                        "java/lang/Double",
                        "parseDouble",
                        "(Ljava/lang/String;)D",
                        &[(&value).into()],
                    )?
                    .d()?)
            };
            let counter = count(1)? + count(2)?;
            let updated;
            let output = if counter > 0.0 {
                let finalAnnotations = env.new_object("java/util/HashMap", "()V", &[])?;
                for annot in &self.annotations {
                    env.with_local_frame(6, |env| -> HtsResult<()> {
                        let key = env.new_string(annot)?;
                        if env
                            .call_method(
                                variant,
                                "hasAttribute",
                                "(Ljava/lang/String;)Z",
                                &[(&key).into()],
                            )?
                            .z()?
                        {
                            let sum = env
                                .call_method(
                                    variant,
                                    "getAttributeAsDouble",
                                    "(Ljava/lang/String;D)D",
                                    &[(&key).into(), 0.0.into()],
                                )?
                                .d()?;
                            let value = env
                                .call_static_method(
                                    "java/lang/Double",
                                    "valueOf",
                                    "(D)Ljava/lang/Double;",
                                    &[(sum / counter).into()],
                                )?
                                .l()?;
                            let average_key = env.new_string(format!("AVERAGE_{annot}"))?;
                            env.call_method(
                                &finalAnnotations,
                                "put",
                                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&average_key).into(), (&value).into()],
                            )?;
                        }
                        Ok(())
                    })?;
                }
                let builder = env.new_object(
                    "htsjdk/variant/variantcontext/VariantContextBuilder",
                    "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                    &[variant.into()],
                )?;
                env.call_method(
                    &builder,
                    "putAttributes",
                    "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                    &[(&finalAnnotations).into()],
                )?;
                updated = env
                    .call_method(
                        builder,
                        "make",
                        "()Lhtsjdk/variant/variantcontext/VariantContext;",
                        &[],
                    )?
                    .l()?;
                &updated
            } else {
                variant
            };
            self.vcfWriter
                .as_mut()
                .expect("onTraversalStart opens the VCF writer")
                .add(env, output)?;
            self.progress.update(env, |_| Ok(Some((location.getContig().to_owned(), location.getStart()))))
        }
    }

    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        use crate::variant_walker_base::writer_arguments::{self,required_field,required_collection};
        let specific = &[
            required_field("output","O","GATKPath"),
            required_collection(ANNOTATION_LIST_LONG_NAME,ANNOTATION_LIST_SHORT_NAME,"String"),
        ];
        writer_arguments::run(env,args,conditional,"CalculateAverageCombinedAnnotations",OWNER,specific,|env,ctx| {
                let opts=ctx.options;
                let mut tool=CalculateAverageCombinedAnnotations {
                    userOutputVariantIntervalFilteringMode:ctx.mode,
                    intervals:&opts.intervals,
                    outputFile:ctx.parsed.path(env,"output")?,
                    traversal_started:false,
                    annotations:ctx.parsed.all(ANNOTATION_LIST_LONG_NAME).to_vec(),
                    vcfWriter:None,
                    reads:ctx.reads,
                    master:ctx.master,
                    reference:opts.reference.as_deref(),
                    dictionary:None,
                    options:ctx.settings,
                    progress:ctx.progress,
                };
                let result = crate::feature_data_source::iterator_with_reference(
                    env,
                    opts.input()?,
                    &opts.intervals,
                    &mut tool,
                    ctx.reference_dictionary,
                    opts.disable_validation,
                )
                .and_then(|_| tool.progress.stop(env))
                .map_err(|e|crate::reference_types::pending(env,e));
                if tool.traversal_started {
                    let closed=tool.closeTool(env);
                    result.and(closed)
                } else {result}
            },
        )
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                let mut failure = crate::reference_types::pending(env, err);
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
                crate::command_line_program::report(env, "CalculateAverageCombinedAnnotations", failure, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
