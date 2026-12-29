//! MTLowHeteroplasmyFilterTool from GATK 4.7.0.0.
use std::process::ExitCode;
#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("MTLowHeteroplasmyFilterTool", args, crate::mt_low_heteroplasmy_filter_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("MTLowHeteroplasmyFilterTool")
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
        gatk_vcf_constants::{AS_FILTER_STATUS_KEY, LOW_HET_FILTER_NAME},
        interval_filtering_vcf_writer::Mode,
        java_stack_trace::{AtJavaSite, Site},
        reference_types::HtsResult,
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::process::ExitCode;
    const OWNER: &str =
        "org.broadinstitute.hellbender.tools.walkers.mutect.filtering.MTLowHeteroplasmyFilterTool";
    use crate::{
        multiple_pass_variant_walker::MultiplePassVariantWalker,
        two_pass_variant_walker::TwoPassVariantWalker,
    };
    const MAX_ALLOWED_LOW_HETS_LONG_NAME: &str = "max-allowed-low-hets";
    const LOW_HET_THRESHOLD_LONG_NAME: &str = "low-het-threshold";
    // Both comparisons in the distributed 4.7.0.0 class inline this final field.
    const LOW_HET_THRESHOLD: f64 = 0.1;
    fn filterName() -> &'static str {
        LOW_HET_FILTER_NAME
    }
    fn getData(env: &mut JNIEnv, g: &JObject) -> HtsResult<Vec<f64>> {
        if let Some(data) = crate::variant_context_getters::getAttributeAsDoubleArray(
            env,
            g,
            crate::gatk_vcf_constants::ALLELE_FRACTION_KEY,
            f64::MAX,
        )? {
            return Ok(data);
        }
        // Arrays.stream(null) supplies the release JDK's exact exception and message.
        env.call_static_method(
            "java/util/Arrays",
            "stream",
            "([D)Ljava/util/stream/DoubleStream;",
            &[(&JObject::null()).into()],
        )?;
        unreachable!("Arrays.stream never accepts a null array")
    }
    fn isSiteLowHeteroplasmy(env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
        let genotypes = env
            .call_method(
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[],
            )?
            .l()?;
        let it = env
            .call_method(genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        let mut found = false;
        while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
            found |= env
                .with_local_frame(24, |env| -> HtsResult<bool> {
                    let g = env
                        .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    Ok(getData(env, &g)
                        .at(
                            env,
                            Site::new(OWNER, "getData", "MTLowHeteroplasmyFilterTool.java", 105),
                        )?
                        .into_iter()
                        .any(|value| value < LOW_HET_THRESHOLD))
                })
                .map_err(|error| {
                    crate::numt_diagnostics::genotype_flat_map_failure(env, vc, error)
                })?;
        }
        Ok(found)
    }
    fn areAllelesArtifacts(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Vec<bool>> {
        let af = env.new_string(crate::gatk_vcf_constants::ALLELE_FRACTION_KEY)?;
        let by_allele = crate::mutect2_allele_filter::getAltDataByAllele(env, vc, |env, g| {
            if env
                .call_method(
                    g,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&af).into()],
                )?
                .z()?
            {
                Ok(Some(getData(env, g).at(
                    env,
                    Site::new(OWNER, "getData", "MTLowHeteroplasmyFilterTool.java", 105),
                )?))
            } else {
                Ok(None)
            }
        })?;
        Ok(by_allele
            .into_iter()
            .map(|(_, entries)| {
                // Double.compare orders any NaN above all numbers, including +infinity.
                let maximum = entries.into_iter().reduce(|a, b| {
                    if b.is_nan() || (!a.is_nan() && a.total_cmp(&b).is_lt()) {
                        b
                    } else {
                        a
                    }
                });
                maximum.unwrap_or(0.0) < LOW_HET_THRESHOLD
            })
            .collect())
    }
    struct MTLowHeteroplasmyFilterTool<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        maxAllowedLowHets: i32,
        unfilteredLowHetSites: i32,
        failedLowHet: bool,
        pass: i32,
        read_summary: String,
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
    impl MTLowHeteroplasmyFilterTool<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut w) = self.vcfWriter.take() {
                w.close(env)?;
            }
            Ok(())
        }
    }
    impl VariantWalker for MTLowHeteroplasmyFilterTool<'_> {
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
                        "MTLowHeteroplasmyFilterTool.java",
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
            self.progress.start(env)
        }
        fn traverse<F>(&mut self, env: &mut JNIEnv, variants: F) -> HtsResult<()>
        where
            F: FnMut(
                &mut JNIEnv,
                &mut Self,
                &crate::variant_walker_base::VariantWalkerBase,
            ) -> HtsResult<()>,
        {
            crate::multiple_pass_variant_walker::traverse(self, env, OWNER, variants)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            self.nthPassApply(env, vc, loc, self.pass).map_err(|e| {
                crate::numt_diagnostics::multi_pass_failure(
                    env,
                    vc,
                    e,
                    &mut self.primary,
                    self.pass,
                )
            })?;
            self.progress.update(env, |_| {
                Ok(Some((loc.getContig().to_owned(), loc.getStart())))
            })
        }
    }
    impl MultiplePassVariantWalker for MTLowHeteroplasmyFilterTool<'_> {
        fn numberOfPasses(&self) -> i32 {
            <Self as TwoPassVariantWalker>::numberOfPasses()
        }
        fn startPass(&mut self, n: i32) {
            self.pass = n;
        }
        fn afterNthPass(&mut self, env: &mut JNIEnv, n: i32) -> HtsResult<()> {
            TwoPassVariantWalker::afterNthPass(self, env, n)
        }
        fn readFilterSummary(&self) -> &str {
            &self.read_summary
        }
    }
    impl TwoPassVariantWalker for MTLowHeteroplasmyFilterTool<'_> {
        fn firstPassApply(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            _loc: &SimpleInterval,
        ) -> HtsResult<()> {
            if env.call_method(vc, "isNotFiltered", "()Z", &[])?.z()?
                && isSiteLowHeteroplasmy(env, vc).at(
                    env,
                    Site::new(
                        OWNER,
                        "firstPassApply",
                        "MTLowHeteroplasmyFilterTool.java",
                        68,
                    ),
                )?
            {
                self.unfilteredLowHetSites = self.unfilteredLowHetSites.wrapping_add(1);
            }
            Ok(())
        }
        fn afterFirstPass(&mut self, _env: &mut JNIEnv) -> HtsResult<()> {
            self.failedLowHet = self.unfilteredLowHetSites > self.maxAllowedLowHets;
            Ok(())
        }
        fn secondPassApply(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            _loc: &SimpleInterval,
        ) -> HtsResult<()> {
            const VCB: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
            let builder = env.new_object(
                VCB,
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            if self.failedLowHet {
                let appliedFilter = areAllelesArtifacts(env, vc)?;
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
                    .at(
                        env,
                        Site::new(
                            OWNER,
                            "secondPassApply",
                            "MTLowHeteroplasmyFilterTool.java",
                            87,
                        ),
                    )?;
                    let key = env.new_string(AS_FILTER_STATUS_KEY)?;
                    let value = env.new_string(merged)?;
                    env.call_method(&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&key).into(),(&value).into()])?;
                }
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
                .at(
                    env,
                    Site::new(
                        OWNER,
                        "secondPassApply",
                        "MTLowHeteroplasmyFilterTool.java",
                        90,
                    ),
                )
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
                MAX_ALLOWED_LOW_HETS_LONG_NAME,
                "",
                "Integer",
                false,
                Some("3"),
                None,
            ),
            field(
                LOW_HET_THRESHOLD_LONG_NAME,
                "",
                "Double",
                false,
                Some("0.1"),
                None,
            ),
        ];
        writer_arguments::run(
            env,
            args,
            conditional,
            "MTLowHeteroplasmyFilterTool",
            OWNER,
            specific,
            |env, ctx| {
                let opts = ctx.options;
                let mut tool = MTLowHeteroplasmyFilterTool {
                    maxAllowedLowHets: ctx
                        .parsed
                        .integer(env, MAX_ALLOWED_LOW_HETS_LONG_NAME)?
                        .unwrap_or(3),
                    unfilteredLowHetSites: 0,
                    failedLowHet: false,
                    pass: 0,
                    read_summary: ctx.read_filter_summary(),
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
                    (Err(failure), Some(primary)) => {
                        crate::numt_diagnostics::finish(env, &primary, failure)
                    }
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
                crate::command_line_program::report(
                    env,
                    "MTLowHeteroplasmyFilterTool",
                    failure,
                    conditional,
                )
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
