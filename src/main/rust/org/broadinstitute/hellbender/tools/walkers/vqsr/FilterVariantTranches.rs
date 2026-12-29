//! FilterVariantTranches from GATK 4.7.0.0.
use std::process::ExitCode;
#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("FilterVariantTranches", args, crate::filter_variant_tranches_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("FilterVariantTranches")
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
        feature_data_source::IndexedFeatureSource,
        gatk_tool::{createVCFWriter, WriterArguments},
        interval_filtering_vcf_writer::Mode,
        java_stack_trace::{AtJavaSite, Site},
        reference_types::{text, Failure, HtsResult},
        sharding_vcf_writer::VariantContextWriter,
        simple_interval::SimpleInterval,
        variant_walker::VariantWalker,
    };
    use jni::{
        objects::{GlobalRef, JObject, JString},
        JNIEnv,
    };
    use std::process::ExitCode;
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.vqsr.FilterVariantTranches";
    use crate::{
        multiple_pass_variant_walker::MultiplePassVariantWalker,
        two_pass_variant_walker::TwoPassVariantWalker,
    };
    const USER: &str = "org.broadinstitute.hellbender.exceptions.UserException";
    const BAD_INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadInput";
    const COMMAND: &str = "org.broadinstitute.barclay.argparser.CommandLineException";
    const BUILDER: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
    const VCB: &str = "Lhtsjdk/variant/variantcontext/VariantContextBuilder;";
    fn site(method: &'static str, line: i32) -> Site {
        Site::new(OWNER, method, "FilterVariantTranches.java", line)
    }
    fn startup_error(code: u8, class: &str, msg: String, frames: &[Site]) -> Failure {
        let mut stack = frames.to_vec();
        stack.extend(crate::gatk_tool::variantWalkerCallers(false));
        Failure(code, msg).with_java_trace(class, &stack)
    }
    fn bad_after(line: i32, msg: String) -> Failure {
        let mut sites = vec![
            site("afterFirstPass", line),
            Site::new(
                "org.broadinstitute.hellbender.engine.TwoPassVariantWalker",
                "afterNthPass",
                "TwoPassVariantWalker.java",
                29,
            ),
            Site::new(
                "org.broadinstitute.hellbender.engine.MultiplePassVariantWalker",
                "traverse",
                "MultiplePassVariantWalker.java",
                44,
            ),
        ];
        let mut callers = crate::gatk_tool::variantWalkerCallers(false);
        callers[0].line = 1126;
        sites.extend(callers);
        Failure(2, format!("Bad input: {msg}")).with_java_trace(BAD_INPUT, &sites)
    }
    fn traversal_user_error(
        env: &mut JNIEnv,
        vc: &JObject,
        class: &str,
        msg: String,
        frames: &[Site],
    ) -> Failure {
        // Preserve actual stream frames using the same failing record. The native user exception
        // and the CLI exit code have their own representation on this class path.
        let detail = (|| -> HtsResult<String> {
            let mut keep = None;
            let failure = crate::numt_diagnostics::native_error(
                env,
                "java.lang.RuntimeException",
                "java/lang/RuntimeException",
                &msg,
                frames,
            )?;
            let failure =
                crate::numt_diagnostics::multi_pass_failure(env, vc, failure, &mut keep, 0);
            let Some(primary) = keep else {
                return Err(failure);
            };
            let rendered = crate::numt_diagnostics::finish(env, &primary, failure)
                .expect_err("finish returns the captured exception");
            let suffix = rendered
                .1
                .strip_prefix("java.lang.RuntimeException")
                .unwrap_or(&rendered.1);
            Ok(format!("{class}{suffix}"))
        })();
        let mut failure = Failure(2, msg);
        failure.2 = detail.ok();
        failure
    }
    fn order(a: f64, b: f64) -> std::cmp::Ordering {
        let canon = |v: f64| if v.is_nan() { f64::NAN } else { v };
        canon(a).total_cmp(&canon(b))
    }
    struct Tranches {
        kind: &'static str,
        tranches: Vec<f64>,
        resourceScores: Vec<f64>,
        cutoffs: Vec<f64>,
        keys: Vec<String>,
        scored: i32,
        filtered: i32,
    }
    impl Tranches {
        fn new(
            env: &mut JNIEnv,
            kind: &'static str,
            raw: Option<&[String]>,
            default: f64,
        ) -> HtsResult<Self> {
            let tranches = match raw {
                Some(args) => args
                    .iter()
                    .map(|v| {
                        let s = env.new_string(v)?;
                        Ok(env
                            .call_static_method(
                                "java/lang/Double",
                                "parseDouble",
                                "(Ljava/lang/String;)D",
                                &[(&s).into()],
                            )?
                            .d()?)
                    })
                    .collect::<HtsResult<_>>()?,
                None => vec![default],
            };
            Ok(Self {
                kind,
                tranches,
                resourceScores: Vec::new(),
                cutoffs: Vec::new(),
                keys: Vec::new(),
                scored: 0,
                filtered: 0,
            })
        }
        fn validateTranches(&mut self, caller: i32) -> HtsResult<()> {
            // NaN is permitted by the two ordered Java comparisons.
            if self.tranches.is_empty()
                || self
                    .tranches
                    .iter()
                    .any(|&v| !v.is_nan() && !(0.0..100.0).contains(&v))
            {
                return Err(startup_error(1,COMMAND,"At least 1 tranche value must be given and all tranches must be greater than 0 and less than 100.".to_owned(),&[site("validateTranches",345),site("onTraversalStart",caller)]));
            }
            self.tranches.sort_by(|a, b| order(*a, *b));
            self.tranches.dedup_by(|a, b| order(*a, *b).is_eq());
            Ok(())
        }
        fn makeCutoffs(&mut self) {
            self.resourceScores.sort_by(|a, b| order(*b, *a));
            if !self.resourceScores.is_empty() {
                self.cutoffs.extend(self.tranches.iter().map(|t| {
                    let index = (t / 100.0 * (self.resourceScores.len() - 1) as f64) as i32;
                    self.resourceScores[index as usize]
                }));
            }
        }
        fn addTrancheHeaderFields(
            &mut self,
            env: &mut JNIEnv,
            info: &str,
            lines: &JObject,
        ) -> HtsResult<()> {
            for (i, &lower) in self.tranches.iter().enumerate() {
                let upper = self.tranches.get(i + 1).copied().unwrap_or(100.0);
                self.keys
                    .push(env.with_local_frame(20, |env| -> HtsResult<String> {
                        let kind = env.new_string(self.kind)?;
                        let key = env.new_string(info)?;
                        let lo = env
                            .call_static_method(
                                "java/lang/Double",
                                "valueOf",
                                "(D)Ljava/lang/Double;",
                                &[lower.into()],
                            )?
                            .l()?;
                        let hi = env
                            .call_static_method(
                                "java/lang/Double",
                                "valueOf",
                                "(D)Ljava/lang/Double;",
                                &[upper.into()],
                            )?
                            .l()?;
                        let name = filterKeyFromTranches(env, &kind, &key, &lo, &hi)?;
                        let desc = filterDescriptionFromTranches(env, &kind, &key, &lo, &hi)?;
                        let line = env.new_object(
                            "htsjdk/variant/vcf/VCFFilterHeaderLine",
                            "(Ljava/lang/String;Ljava/lang/String;)V",
                            &[(&name).into(), (&desc).into()],
                        )?;
                        env.call_method(lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
                        let value: String = env.get_string(&name)?.into();
                        Ok(value)
                    })?);
            }
            Ok(())
        }
        fn isTrancheFiltered(&self, score: f64) -> bool {
            self.cutoffs.first().is_some_and(|&v| score <= v)
        }
        fn filterStringFromScore(&self, score: f64) -> HtsResult<&str> {
            let index = self
                .cutoffs
                .iter()
                .position(|&v| score > v)
                .unwrap_or(self.keys.len());
            if index == 0 {
                return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Trying to add a filter to a passing variant.".into()));
            }
            Ok(&self.keys[index - 1])
        }
    }
    fn filterKeyFromTranches<'j>(
        env: &mut JNIEnv<'j>,
        kind: &JObject,
        key: &JObject,
        lo: &JObject,
        hi: &JObject,
    ) -> HtsResult<JString<'j>> {
        format_java(env, "%s_%s_Tranche_%.2f_%.2f", &[key, kind, lo, hi])
    }
    fn filterDescriptionFromTranches<'j>(
        env: &mut JNIEnv<'j>,
        kind: &JObject,
        key: &JObject,
        lo: &JObject,
        hi: &JObject,
    ) -> HtsResult<JString<'j>> {
        format_java(
            env,
            "%s truth resource sensitivity between %.2f and %.2f for info key %s",
            &[kind, lo, hi, key],
        )
    }
    fn format_java<'j>(
        env: &mut JNIEnv<'j>,
        template: &str,
        args: &[&JObject],
    ) -> HtsResult<JString<'j>> {
        let fmt = env.new_string(template)?;
        let values =
            env.new_object_array(args.len() as i32, "java/lang/Object", JObject::null())?;
        for (i, obj) in args.iter().enumerate() {
            env.set_object_array_element(&values, i as i32, *obj)?;
        }
        Ok(JString::from(
            env.call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&fmt).into(), (&values).into()],
            )?
            .l()?,
        ))
    }
    struct FilterVariantTranches<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,
        infoKey: String,
        null_info_key: bool,
        removeOldFilters: bool,
        snps: Tranches,
        indels: Tranches,
        resources: &'a mut [IndexedFeatureSource],
        commandLine: String,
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
    impl FilterVariantTranches<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            crate::command_line_program::toolInfo(env,OWNER,&format!("Filtered {} SNPs out of {} and filtered {} indels out of {} with INFO score: {}.",self.snps.filtered,self.snps.scored,self.indels.filtered,self.indels.scored,self.infoKey))?;
            if let Some(mut w) = self.vcfWriter.take() {
                w.close(env)?;
            }
            Ok(())
        }
    }
    impl VariantWalker for FilterVariantTranches<'_> {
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
        fn secondaryDictionaries(&self) -> Vec<GlobalRef> {
            self.resources
                .iter()
                .filter_map(|r| r.dict.clone())
                .collect()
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
            self.snps.validateTranches(167)?;
            self.indels.validateTranches(168)?;
            let out = match self.outputVcf.as_ref() {
                Some(path) => crate::gatk_path::toPath(env, path.as_obj())?,
                None => {
                    return Err(crate::gatk_tool::nullVCFWriterPath(Site::new(
                        OWNER,
                        "onTraversalStart",
                        "FilterVariantTranches.java",
                        169,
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
            self.vcfWriter = Some(writer);
            self.writeVCFHeader(env, header)?;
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
                if e.0 != 3 {
                    return e;
                }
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
    impl MultiplePassVariantWalker for FilterVariantTranches<'_> {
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
    impl TwoPassVariantWalker for FilterVariantTranches<'_> {
        fn firstPassApply(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            loc: &SimpleInterval,
        ) -> HtsResult<()> {
            let key = env.new_string(&self.infoKey)?;
            if !env
                .call_method(
                    vc,
                    "hasAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()],
                )?
                .z()?
            {
                return Ok(());
            }
            let snp = env.call_method(vc, "isSNP", "()Z", &[])?.z()?;
            if snp {
                self.snps.scored = self.snps.scored.wrapping_add(1);
            } else if env.call_method(vc, "isIndel", "()Z", &[])?.z()? {
                self.indels.scored = self.indels.scored.wrapping_add(1);
            }
            let mut alt_ref = None;
            for resource in self.resources.iter_mut() {
                let context = crate::feature_context::FeatureContext::new(Some(resource), Some(loc));
                let features = context.getValuesAtStart(env, loc.getStart()).map_err(|error| {
                    if error.0 != 2 {
                        return error;
                    }
                    let frames = [
                        Site::new(
                            "org.broadinstitute.hellbender.engine.FeatureDataSource",
                            "queryAndPrefetch",
                            "FeatureDataSource.java",
                            580,
                        ),
                        Site::new(
                            "org.broadinstitute.hellbender.engine.FeatureManager",
                            "getFeatures",
                            "FeatureManager.java",
                            363,
                        ),
                        Site::new(
                            "org.broadinstitute.hellbender.engine.FeatureContext",
                            "getValues",
                            "FeatureContext.java",
                            173,
                        ),
                        Site::new(
                            "org.broadinstitute.hellbender.engine.FeatureContext",
                            "getValues",
                            "FeatureContext.java",
                            125,
                        ),
                        site("firstPassApply", 184),
                    ];
                    traversal_user_error(env, vc, USER, error.1, &frames)
                })?;
                for feature in features {
                    let (ref1, alts) = match &alt_ref {
                        Some(x) => x,
                        None => alt_ref.insert((
                            env.call_method(
                                vc,
                                "getReference",
                                "()Lhtsjdk/variant/variantcontext/Allele;",
                                &[],
                            )?
                            .l()?,
                            env.call_method(vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?
                                .l()?,
                        )),
                    };
                    let matched=env.with_local_frame(24,|env|->HtsResult<bool>{
                        let ref2=env.call_method(feature.as_obj(),"getReference","()Lhtsjdk/variant/variantcontext/Allele;",&[])?.l()?;
                        let other=env.call_method(feature.as_obj(),"getAlternateAlleles","()Ljava/util/List;",&[])?.l()?;
                        let count=env.call_method(alts,"size","()I",&[])?.i()?;
                        for i in 0..count{
                            let alt=env.call_method(alts,"get","(I)Ljava/lang/Object;",&[i.into()])?.l()?;let alt=env.auto_local(alt);
                            match crate::gatk_variant_context_utils::isAlleleInList(env,ref1,&alt,&ref2,&other){
                                Ok(true)=>return Ok(true),Ok(false)=>{},Err(e)=>{
                                    if !env.exception_check()? {return Err(e.into());}
                                    let cause=env.exception_occurred()?;env.exception_clear()?;
                                    if !env.is_instance_of(&cause,"java/lang/IllegalStateException")?{env.throw(cause)?;return Err(e.into());}
                                    let one=text(env,ref1,"toString")?;let two=text(env,&ref2,"toString")?;
                                    let msg=format!("Bad input: The provided variant file(s) have inconsistent references for the same position(s) at {}:{}, {} in input vs. {} in resource",loc.getContig(),loc.getStart(),one,two);
                                    return Err(traversal_user_error(env,vc,BAD_INPUT,msg,&[site("firstPassApply",197)]));
                                }
                            }
                        }
                        Ok(false)
                    })?;
                    if matched {
                        let score = score(env, vc, &key, if snp { 189 } else { 192 })?;
                        (if snp {
                            &mut self.snps
                        } else {
                            &mut self.indels
                        })
                        .resourceScores
                        .push(score);
                        return Ok(());
                    }
                }
            }
            Ok(())
        }
        fn afterFirstPass(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            let ns = self.snps.scored;
            let ni = self.indels.scored;
            let rs = self.snps.resourceScores.len();
            let ri = self.indels.resourceScores.len();
            crate::command_line_program::toolInfo(
                env,
                OWNER,
                &format!(
                    "Found {ns} SNPs and {ni} indels with INFO score key:{}.",
                    self.infoKey
                ),
            )?;
            crate::command_line_program::toolInfo(
                env,
                OWNER,
                &format!("Found {rs} SNPs and {ri} indels in the resources."),
            )?;
            if ns == 0 && ni == 0 {
                return Err(bad_after(
                    211,
                    format!(
                        "VCF contains no variants or no variants with INFO score key \"{}\"",
                        self.infoKey
                    ),
                ));
            }
            if rs == 0 && ri == 0 {
                return Err(bad_after(215,"Neither SNP nor indel resource contains variants overlapping input.  Filtering cannot be performed.".into()));
            }
            if ns > 0 && rs == 0 {
                return Err(bad_after(219,"SNPs are present in input VCF, but cannot be filtered because no overlapping SNPs were found in the resources.".into()));
            }
            if ni > 0 && ri == 0 {
                return Err(bad_after(223,"Indels are present in input VCF, but cannot be filtered because no overlapping indels were found in the resources.".into()));
            }
            self.snps.makeCutoffs();
            self.indels.makeCutoffs();
            Ok(())
        }
        fn secondPassApply(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            _loc: &SimpleInterval,
        ) -> HtsResult<()> {
            let builder = env.new_object(
                BUILDER,
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            if self.removeOldFilters {
                env.call_method(&builder, "unfiltered", format!("(){VCB}"), &[])?;
            }
            let key = env.new_string(&self.infoKey)?;
            if env
                .call_method(
                    vc,
                    "hasAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()],
                )?
                .z()?
            {
                let value = score(env, vc, &key, 254)?;
                let tranche = if env.call_method(vc, "isSNP", "()Z", &[])?.z()?
                    && self.snps.isTrancheFiltered(value)
                {
                    Some(&mut self.snps)
                } else if env.call_method(vc, "isIndel", "()Z", &[])?.z()?
                    && self.indels.isTrancheFiltered(value)
                {
                    Some(&mut self.indels)
                } else {
                    None
                };
                if let Some(x) = tranche {
                    let filter = env.new_string(x.filterStringFromScore(value)?)?;
                    env.call_method(
                        &builder,
                        "filter",
                        format!("(Ljava/lang/String;){VCB}"),
                        &[(&filter).into()],
                    )?;
                    x.filtered = x.filtered.wrapping_add(1);
                }
            }
            let filters = env
                .call_method(&builder, "getFilters", "()Ljava/util/Set;", &[])?
                .l()?;
            if filters.is_null() || env.call_method(filters, "isEmpty", "()Z", &[])?.z()? {
                env.call_method(&builder, "passFilters", format!("(){VCB}"), &[])?;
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
                .at(env, site("secondPassApply", 268))
        }
    }
    fn score(env: &mut JNIEnv, vc: &JObject, key: &JObject, line: i32) -> HtsResult<f64> {
        let owner = if line == 254 {
            "secondPassApply"
        } else {
            "firstPassApply"
        };
        let raw = env
            .call_method(
                vc,
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[key.into()],
            )?
            .l()?;
        if !raw.is_null() && !env.is_instance_of(&raw, "java/lang/String")? {
            // String.compareTo(Object) performs the same JVM checkcast to String.
            let empty = env.new_string("")?;
            let _ = env.call_method(
                &empty,
                "compareTo",
                "(Ljava/lang/Object;)I",
                &[(&raw).into()],
            );
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            let msg = text(env, &cause, "getMessage")?;
            return Err(crate::numt_diagnostics::native_error(
                env,
                "java.lang.ClassCastException",
                "java/lang/ClassCastException",
                &msg,
                &[site(owner, line)],
            )?);
        }
        Ok(env
            .call_static_method(
                "java/lang/Double",
                "parseDouble",
                "(Ljava/lang/String;)D",
                &[(&raw).into()],
            )
            .at(env, site(owner, line))?
            .d()?)
    }
    impl FilterVariantTranches<'_> {
        fn writeVCFHeader(&mut self, env: &mut JNIEnv, input: &JObject) -> HtsResult<()> {
            let sorted = env
                .call_method(input, "getMetaDataInSortedOrder", "()Ljava/util/Set;", &[])?
                .l()?;
            let lines = env.new_object(
                "java/util/LinkedHashSet",
                "(Ljava/util/Collection;)V",
                &[(&sorted).into()],
            )?;
            let key = env.new_string(&self.infoKey)?;
            if self.null_info_key
                || env
                    .call_method(
                        input,
                        "getInfoHeaderLine",
                        "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                        &[(&key).into()],
                    )?
                    .l()?
                    .is_null()
            {
                return Err(startup_error(
                    2,
                    USER,
                    format!(
                        "Input VCF does not contain a header line for specified info key:{}",
                        self.infoKey
                    ),
                    &[site("writeVCFHeader", 290), site("onTraversalStart", 170)],
                ));
            }
            if self.removeOldFilters {
                let it = env
                    .call_method(&lines, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
                    let line = env
                        .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    let line = env.auto_local(line);
                    if env.is_instance_of(&line, "htsjdk/variant/vcf/VCFFilterHeaderLine")? {
                        env.call_method(&it, "remove", "()V", &[])?;
                    }
                }
            }
            self.snps
                .addTrancheHeaderFields(env, &self.infoKey, &lines)?;
            self.indels
                .addTrancheHeaderFields(env, &self.infoKey, &lines)?;
            let source = env
                .call_method(input, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                .l()?;
            let samples = env.new_object(
                "java/util/TreeSet",
                "(Ljava/util/Collection;)V",
                &[(&source).into()],
            )?;
            let defaults = crate::gatk_tool::getDefaultToolVCFHeaderLines(
                env,
                self.options.addOutputVCFCommandLine,
                "FilterVariantTranches",
                &self.commandLine,
            )?;
            env.call_method(
                &lines,
                "addAll",
                "(Ljava/util/Collection;)Z",
                &[(&defaults).into()],
            )?;
            let header = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;Ljava/util/Set;)V",
                &[(&lines).into(), (&samples).into()],
            )?;
            self.vcfWriter
                .as_mut()
                .expect("onTraversalStart opens the writer")
                .writeHeader(env, &header)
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
                "snp-tranche",
                "snp-tranche",
                "Double",
                true,
                Some("99.95"),
                None,
            ),
            field(
                "indel-tranche",
                "indel-tranche",
                "Double",
                true,
                Some("99.4"),
                None,
            ),
            writer_arguments::required_collection("resource", "", "FeatureInput"),
            field(
                "info-key",
                "info-key",
                "String",
                false,
                Some("CNN_2D"),
                None,
            ),
            field(
                "invalidate-previous-filters",
                "",
                "Boolean",
                false,
                Some("false"),
                None,
            ),
        ];
        writer_arguments::run(
            env,
            args,
            conditional,
            "FilterVariantTranches",
            OWNER,
            specific,
            |env, ctx| {
                let opts = ctx.options;
                let mut resources = Vec::new();
                // Close every opened resource even if a later reader or the walker fails to initialize.
                let result = (|| -> HtsResult<()> {
                    for (i, path) in ctx.parsed.all("resource").iter().enumerate() {
                        let tag = ctx.parsed.tag("resource", i);
                        resources.push(IndexedFeatureSource::open(
                            env,
                            crate::feature_input::FeatureInput::from_argument(path, tag),
                            opts.reference.as_deref(),
                        )?);
                    }
                    let mut tool = FilterVariantTranches {
                        snps: Tranches::new(env, "SNP", ctx.parsed.collection("snp-tranche"), 99.95)?,
                        indels: Tranches::new(
                            env,
                            "INDEL",
                            ctx.parsed.collection("indel-tranche"),
                            99.4,
                        )?,
                        null_info_key: ctx
                            .parsed
                            .collection("info-key")
                            .is_some_and(<[String]>::is_empty),
                        infoKey: ctx
                            .parsed
                            .collection("info-key")
                            .map_or("CNN_2D", |values| {
                                values.first().map_or("null", String::as_str)
                            })
                            .to_owned(),
                        resources: &mut resources,
                        removeOldFilters: ctx.parsed.boolean("invalidate-previous-filters", false),
                        commandLine: ctx.command.clone(),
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
                })().map_err(|e| crate::reference_types::pending(env, e));
                resources.iter().fold(result, |first, r| {
                    let closed = env
                        .call_method(r.reader.as_obj(), "close", "()V", &[])
                        .map(|_| ())
                        .map_err(|e| crate::reference_types::pending(env, e.into()));
                    first.and(closed)
                })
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
                    "FilterVariantTranches",
                    failure,
                    conditional,
                )
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
