//! NuMTFilterTool from GATK 4.7.0.0.
use std::process::ExitCode;
#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("NuMTFilterTool", args, crate::numt_filter_tool_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("NuMTFilterTool")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(s) => ExitCode::from(s.code().and_then(|v| v.try_into().ok()).unwrap_or(1)),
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
        gatk_tool::{createVCFWriter, WriterArguments},
        gatk_vcf_constants::{AS_FILTER_STATUS_KEY, POSSIBLE_NUMT_FILTER_NAME},
        interval_filtering_vcf_writer::Mode,
        java_stack_trace::{AtJavaSite, Site},
        reference_types::HtsResult,
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JIntArray, JObject},
        JNIEnv,
    };
    use std::process::ExitCode;
    const OWNER: &str =
        "org.broadinstitute.hellbender.tools.walkers.mutect.filtering.NuMTFilterTool";
    const MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME: &str = "autosomal-coverage";
    const MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME: &str = "max-numt-autosomal-copies";
    const DEFAULT_MEDIAN_AUTOSOMAL_COVERAGE: f64 = 0.0;
    const DEFAULT_MAX_NUMT_AUTOSOMAL_COPIES: f64 = 4.0;
    const LOWER_BOUND_PROB: f64 = 0.01;
    fn getMaxAltDepthCutoff(
        env: &mut JNIEnv,
        maxNuMTAutosomalCopies: f64,
        medianAutosomalCoverage: f64,
    ) -> HtsResult<i32> {
        let mean = medianAutosomalCoverage * maxNuMTAutosomalCopies / 2.0;
        let poisson = env.new_object(
            "org/apache/commons/math3/distribution/PoissonDistribution",
            "(D)V",
            &[mean.into()],
        )?;
        Ok(env
            .call_method(
                poisson,
                "inverseCumulativeProbability",
                "(D)I",
                &[(1.0 - LOWER_BOUND_PROB).into()],
            )?
            .i()?)
    }
    fn filterName() -> &'static str {
        POSSIBLE_NUMT_FILTER_NAME
    }
    fn getData(env: &mut JNIEnv, g: &JObject) -> HtsResult<Vec<i32>> {
        let ad = JIntArray::from(env.call_method(g, "getAD", "()[I", &[])?.l()?);
        let mut values = vec![0; env.get_array_length(&ad)? as usize];
        env.get_int_array_region(&ad, 0, &mut values)?;
        Ok(values)
    }
    struct NuMTFilterTool<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        medianAutosomalCoverage: f64,
        maxNuMTAutosomalCopies: f64,
        maxAltDepthCutoff: i32,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        dictionary: Option<GlobalRef>,
        outputVcf: Option<GlobalRef>,
        primary: Option<GlobalRef>,
        reference: Option<&'a str>,
        progress: crate::progress_meter::ProgressMeter,
        vcfWriter: Option<Box<dyn VariantContextWriter>>,
        options: WriterArguments,
    }
    impl NuMTFilterTool<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut w) = self.vcfWriter.take() {
                w.close(env)?;
            }
            Ok(())
        }
    }
    impl VariantWalker for NuMTFilterTool<'_> {
        fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
            Some(crate::feature_data_source::GenomicsDBOptions {
                reference: self.reference,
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
            let filter = crate::gatk_vcf_header_lines::getFilterLine(env, filterName())?;
            env.call_method(
                header,
                "addMetaDataLine",
                "(Lhtsjdk/variant/vcf/VCFHeaderLine;)V",
                &[(&filter).into()],
            )?;
            let out = match self.outputVcf.as_ref() {
                Some(path) => crate::gatk_path::toPath(env, path.as_obj())?,
                None => {
                    return Err(crate::gatk_tool::nullVCFWriterPath(Site::new(
                        OWNER,
                        "onTraversalStart",
                        "NuMTFilterTool.java",
                        61,
                    )))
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
            self.vcfWriter.insert(writer).writeHeader(env, header)?;
            if self.maxNuMTAutosomalCopies > 0.0 && self.medianAutosomalCoverage > 0.0 {
                self.maxAltDepthCutoff = getMaxAltDepthCutoff(
                    env,
                    self.maxNuMTAutosomalCopies,
                    self.medianAutosomalCoverage,
                )?;
            }
            self.progress.start(env)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            (|| -> HtsResult<()> {
            const VCB: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
            let builder = env.new_object(
                VCB,
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            let by_allele = crate::mutect2_allele_filter::getDataByAllele(env, vc, |env, g| {
                if env.call_method(g, "hasAD", "()Z", &[])?.z()? {
                    Ok(Some(getData(env, g)?))
                } else {
                    Ok(None)
                }
            })?;
            let reference = env
                .call_method(
                    vc,
                    "getReference",
                    "()Lhtsjdk/variant/variantcontext/Allele;",
                    &[],
                )?
                .l()?;
            let mut appliedFilter = Vec::new();
            for (allele, values) in by_allele {
                if !env
                    .call_method(
                        &reference,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[(&allele).into()],
                    )?
                    .z()?
                {
                    appliedFilter
                        .push(values.into_iter().max().unwrap_or(0) < self.maxAltDepthCutoff);
                }
            }
            if !appliedFilter.contains(&false) {
                let id = env.new_string(filterName())?;
                env.call_method(
                    &builder,
                    "filter",
                    "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                    &[(&id).into()],
                )?;
            }
            if appliedFilter.contains(&true) {
                let merged = crate::allele_filter_utils::getMergedASFilterString(
                    env,
                    vc,
                    &appliedFilter,
                    filterName(),
                )
                .at(env, Site::new(OWNER, "apply", "NuMTFilterTool.java", 89))?;
                let key = env.new_string(AS_FILTER_STATUS_KEY)?;
                let value = env.new_string(merged)?;
                env.call_method(&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&key).into(),(&value).into()])?;
            }
            let result = env
                .call_method(
                    builder,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/VariantContext;",
                    &[],
                )?
                .l()?;
            self.vcfWriter
                .as_mut()
                .expect("onTraversalStart opens the writer")
                .add(env, &result)
            })().map_err(|e|crate::numt_diagnostics::application_failure(env,vc,e,&mut self.primary))?;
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
            writer_arguments::required_field("output", "O", "GATKPath"),
            field(
                MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME,
                "",
                "Double",
                false,
                Some("0.0"),
                None,
            ),
            field(
                MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME,
                "",
                "Double",
                false,
                Some("4.0"),
                None,
            ),
        ];
        writer_arguments::run(
            env,
            args,
            conditional,
            "NuMTFilterTool",
            OWNER,
            specific,
            |env, ctx| {
                let opts = ctx.options;
                let mut number = |key: &str, default: f64| -> HtsResult<f64> {
                    match ctx.parsed.one(key) {
                        Some(value) => {
                            let raw = env.new_string(value)?;
                            Ok(env
                                .call_static_method(
                                    "java/lang/Double",
                                    "parseDouble",
                                    "(Ljava/lang/String;)D",
                                    &[(&raw).into()],
                                )?
                                .d()?)
                        }
                        None => Ok(default),
                    }
                };
                let mut tool = NuMTFilterTool {
                    medianAutosomalCoverage: number(
                        MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME,
                        DEFAULT_MEDIAN_AUTOSOMAL_COVERAGE,
                    )?,
                    maxNuMTAutosomalCopies: number(
                        MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME,
                        DEFAULT_MAX_NUMT_AUTOSOMAL_COPIES,
                    )?,
                    maxAltDepthCutoff: 0,
                    userOutputVariantIntervalFilteringMode: ctx.mode,
                    intervals: &opts.intervals,
                    outputVcf: ctx.parsed.path(env, "output")?,
                    primary: None,
                    reference: opts.reference.as_deref(),
                    progress: ctx.progress,
                    reads: ctx.reads,
                    master: ctx.master,
                    dictionary: None,
                    vcfWriter: None,
                    options: ctx.settings,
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
                match (result, tool.primary) {
                    (Err(failure), Some(primary)) => crate::numt_diagnostics::finish(env, &primary, failure),
                    (Err(failure), None) => Err(failure),
                    (Ok(()), _) => close,
                }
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
                crate::command_line_program::report(env, "NuMTFilterTool", failure, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
