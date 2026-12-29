//! AnnotateVcfWithExpectedAlleleFraction from GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("AnnotateVcfWithExpectedAlleleFraction", args, crate::annotate_expected_allele_fraction_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("AnnotateVcfWithExpectedAlleleFraction")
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
    use crate::mixing_fraction::{fraction_error, MixingFraction};
    use crate::reference_types::MethodReference;
    use crate::{
        gatk_tool::{createVCFWriter, WriterArguments},
        interval_filtering_vcf_writer::Mode,
        reference_types::HtsResult,
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::objects::JDoubleArray;
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::process::ExitCode;

    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.validation.AnnotateVcfWithExpectedAlleleFraction";
    pub const MIXING_FRACTIONS_TABLE_NAME: &str = "mixing-fractions";
    pub const EXPECTED_ALLELE_FRACTION_NAME: &str = "AF_EXP";
    fn weight(env: &mut JNIEnv, genotype: &JObject) -> HtsResult<f64> {
        if env.call_method(genotype, "isHomVar", "()Z", &[])?.z()? {
            Ok(1.0)
        } else if env.call_method(genotype, "isHet", "()Z", &[])?.z()? {
            Ok(0.5)
        } else {
            Ok(0.0)
        }
    }

    fn start_error(
        env: &mut JNIEnv,
        failure: crate::reference_types::Failure,
        line: i32,
    ) -> crate::reference_types::Failure {
        let mut frames = vec![Site::new(
            OWNER,
            "onTraversalStart",
            "AnnotateVcfWithExpectedAlleleFraction.java",
            line,
        )];
        frames.extend(crate::gatk_tool::variantWalkerCallers(false));
        fraction_error(env, failure, &frames)
    }

    // Immutable JDK entries carry the two getters of each decoded Rust MixingFraction.
    fn collect_fractions<'j>(
        env: &mut JNIEnv<'j>,
        rows: &[MixingFraction],
    ) -> HtsResult<JObject<'j>> {
        let pairs = env.new_object("java/util/ArrayList", "()V", &[])?;
        for row in rows {
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let sample = match row.getSample() {
                    Some(s) => JObject::from(env.new_string(s)?),
                    None => JObject::null(),
                };
                let fraction = env
                    .call_static_method(
                        "java/lang/Double",
                        "valueOf",
                        "(D)Ljava/lang/Double;",
                        &[row.getMixingFraction().into()],
                    )?
                    .l()?;
                let pair = env.new_object(
                    "java/util/AbstractMap$SimpleImmutableEntry",
                    "(Ljava/lang/Object;Ljava/lang/Object;)V",
                    &[(&sample).into(), (&fraction).into()],
                )?;
                env.call_method(&pairs, "add", "(Ljava/lang/Object;)Z", &[(&pair).into()])?;
                Ok(())
            })?;
        }
        let getter = |name| MethodReference {
            owner: "java/util/Map$Entry",
            name,
            method: "()Ljava/lang/Object;",
            sam: "apply",
            factory: "()Ljava/util/function/Function;",
            erased: "(Ljava/lang/Object;)Ljava/lang/Object;",
            typed: "(Ljava/util/Map$Entry;)Ljava/lang/Object;",
        };
        let key = getter("getKey").link(env, "htsjdk/variant/vcf/VCFHeader", None)?;
        let val = getter("getValue").link(env, "htsjdk/variant/vcf/VCFHeader", None)?;
        let collector = env.call_static_method(
            "java/util/stream/Collectors",
            "toMap",
            "(Ljava/util/function/Function;Ljava/util/function/Function;)Ljava/util/stream/Collector;",
            &[(&key).into(), (&val).into()],
        )?.l()?;
        let stream = env
            .call_method(pairs, "stream", "()Ljava/util/stream/Stream;", &[])?
            .l()?;
        Ok(env
            .call_method(
                stream,
                "collect",
                "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
                &[(&collector).into()],
            )?
            .l()?)
    }

    fn sample_order(env: &mut JNIEnv, header: &JObject, map: &JObject) -> HtsResult<GlobalRef> {
        let getter = MethodReference {
            owner: "java/util/Map",
            name: "get",
            method: "(Ljava/lang/Object;)Ljava/lang/Object;",
            sam: "applyAsDouble",
            factory: "(Ljava/util/Map;)Ljava/util/function/ToDoubleFunction;",
            erased: "(Ljava/lang/Object;)D",
            typed: "(Ljava/lang/String;)D",
        }
        .link(env, "htsjdk/variant/vcf/VCFHeader", Some(map))?;
        let names = env
            .call_method(
                header,
                "getSampleNamesInOrder",
                "()Ljava/util/ArrayList;",
                &[],
            )?
            .l()?;
        let stream = env
            .call_method(names, "stream", "()Ljava/util/stream/Stream;", &[])?
            .l()?;
        let mapped = env
            .call_method(
                stream,
                "mapToDouble",
                "(Ljava/util/function/ToDoubleFunction;)Ljava/util/stream/DoubleStream;",
                &[(&getter).into()],
            )?
            .l()?;
        let fractions = env.call_method(mapped, "toArray", "()[D", &[])?.l()?;
        Ok(env.new_global_ref(fractions)?)
    }
    struct AnnotateVcfWithExpectedAlleleFraction<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        outputVcf: Option<GlobalRef>,
        progress: crate::progress_meter::ProgressMeter,
        reference: Option<&'a str>,
        inputMixingFractions: Option<GlobalRef>,
        mixingFractionsInSampleOrder: Option<GlobalRef>,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        dictionary: Option<GlobalRef>,
        vcfWriter: Option<Box<dyn VariantContextWriter>>,
        options: WriterArguments,
        commandLine: String,
    }
    impl AnnotateVcfWithExpectedAlleleFraction<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut writer) = self.vcfWriter.take() {
                writer.close(env)?;
            }
            Ok(())
        }
    }
    impl VariantWalker for AnnotateVcfWithExpectedAlleleFraction<'_> {
        fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
            Some(crate::feature_data_source::GenomicsDBOptions {
                reference: self.reference,
                ..Default::default()
            })
        }
        fn needsTraversalDictionary(&self) -> bool {
            true
        }
        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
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
            if self.userOutputVariantIntervalFilteringMode != Mode::Anywhere
                && !self.intervals.intervalsSpecified()
            {
                return Err(crate::gatk_tool::missingOutputFilteringIntervals());
            }
            crate::command_line_program::toolInfo(env, OWNER, "Done initializing engine")?;
            let lines = env
                .call_method(header, "getMetaDataInSortedOrder", "()Ljava/util/Set;", &[])?
                .l()?;
            let lines = env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[(&lines).into()],
            )?;
            let name = env.new_string(EXPECTED_ALLELE_FRACTION_NAME)?;
            let kind = env
                .get_static_field(
                    "htsjdk/variant/vcf/VCFHeaderLineType",
                    "Float",
                    "Lhtsjdk/variant/vcf/VCFHeaderLineType;",
                )?
                .l()?;
            let desc = env.new_string("expected allele fraction in pooled bam")?;
            let info = env.new_object(
                "htsjdk/variant/vcf/VCFInfoHeaderLine",
                "(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",
                &[(&name).into(), 1.into(), (&kind).into(), (&desc).into()],
            )?;
            env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&info).into()])?;
            let names = env
                .call_method(header, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                .l()?;
            let output = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;Ljava/util/List;)V",
                &[(&lines).into(), (&names).into()],
            )?;
            // Upstream constructs the header before adding its default lines to the source set.
            let extras = crate::gatk_tool::getDefaultToolVCFHeaderLines(
                env,
                self.options.addOutputVCFCommandLine,
                "AnnotateVcfWithExpectedAlleleFraction",
                &self.commandLine,
            )?;
            env.call_method(
                &lines,
                "addAll",
                "(Ljava/util/Collection;)Z",
                &[(&extras).into()],
            )?;
            let out = match self.outputVcf.as_ref() {
                Some(path) => crate::gatk_path::toPath(env, path.as_obj())?,
                None => {
                    return Err(crate::gatk_tool::nullVCFWriterPath(
                        crate::java_stack_trace::Site::new(
                            OWNER,
                            "onTraversalStart",
                            "AnnotateVcfWithExpectedAlleleFraction.java",
                            89,
                        ),
                    ))
                }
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
            )?;
            self.vcfWriter.insert(writer).writeHeader(env, &output)?;
            let file = self
                .inputMixingFractions
                .as_ref()
                .map(GlobalRef::as_obj)
                .unwrap_or(&null);
            let records = MixingFraction::readMixingFractions(env, file)
                .map_err(|e| start_error(env, e, 92))?;
            let map = collect_fractions(env, &records).map_err(|e| start_error(env, e, 94))?;
            self.mixingFractionsInSampleOrder =
                Some(sample_order(env, header, &map).map_err(|e| start_error(env, e, 96))?);
            self.progress.start(env)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            let genotypes = env
                .call_method(
                    vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[],
                )?
                .l()?;
            let iter = env
                .call_method(&genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
                .l()?;
            let mut weights = Vec::new();
            while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
                weights.push(env.with_local_frame(4, |env| {
                    let g = env
                        .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    weight(env, &g)
                })?);
            }
            let array = env.new_double_array(weights.len() as i32)?;
            env.set_double_array_region(&array, 0, &weights)?;
            let mix = self
                .mixingFractionsInSampleOrder
                .as_ref()
                .expect("mixing fractions installed at traversal start");
            let products = JDoubleArray::from(
                env.call_static_method(
                    "org/apache/commons/math3/util/MathArrays",
                    "ebeMultiply",
                    "([D[D)[D",
                    &[(&array).into(), mix.as_obj().into()],
                )?
                .l()?,
            );
            env.get_double_array_region(products, 0, &mut weights)?;
            let value = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[crate::math_utils::sum(&weights).into()],
                )?
                .l()?;
            let builder = env.new_object(
                "htsjdk/variant/variantcontext/VariantContextBuilder",
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            let attr = env.new_string(EXPECTED_ALLELE_FRACTION_NAME)?;
            env.call_method(&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&attr).into(),(&value).into()])?;
            let annotated = env
                .call_method(
                    &builder,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/VariantContext;",
                    &[],
                )?
                .l()?;
            self.vcfWriter
                .as_mut()
                .expect("the VCF writer is open")
                .add(env, &annotated)?;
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
        use crate::variant_walker_base::writer_arguments::{self, field};
        let specific = &[
            field("output", "O", "GATKPath", false, None, None),
            writer_arguments::required_field(
                MIXING_FRACTIONS_TABLE_NAME,
                MIXING_FRACTIONS_TABLE_NAME,
                "File",
            ),
        ];
        writer_arguments::run(
            env,
            args,
            conditional,
            "AnnotateVcfWithExpectedAlleleFraction",
            OWNER,
            specific,
            |env, ctx| {
                let opts = ctx.options;
                let mut tool = AnnotateVcfWithExpectedAlleleFraction {
                    userOutputVariantIntervalFilteringMode: ctx.mode,
                    intervals: &opts.intervals,
                    outputVcf: ctx.parsed.path(env, "output")?,
                    inputMixingFractions: ctx
                        .parsed
                        .one(MIXING_FRACTIONS_TABLE_NAME)
                        .map(|s| -> HtsResult<GlobalRef> {
                            let raw = env.new_string(s)?;
                            let file = env.new_object(
                                "java/io/File",
                                "(Ljava/lang/String;)V",
                                &[(&raw).into()],
                            )?;
                            Ok(env.new_global_ref(file)?)
                        })
                        .transpose()?,
                    mixingFractionsInSampleOrder: None,
                    reads: ctx.reads,
                    master: ctx.master,
                    dictionary: None,
                    vcfWriter: None,
                    options: ctx.settings,
                    commandLine: ctx.command,
                    progress: ctx.progress,
                    reference: opts.reference.as_deref(),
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
                .map_err(|e| crate::reference_types::pending(env, e));
                let close = tool.closeTool(env);
                result?;
                close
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
                crate::command_line_program::report(
                    env,
                    "AnnotateVcfWithExpectedAlleleFraction",
                    failure,
                    conditional,
                )
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
