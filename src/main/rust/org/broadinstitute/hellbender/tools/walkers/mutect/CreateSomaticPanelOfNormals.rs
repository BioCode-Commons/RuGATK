//! CreateSomaticPanelOfNormals from GATK 4.7.0.0.
use std::process::ExitCode;
#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("CreateSomaticPanelOfNormals", args, crate::create_somatic_panel_of_normals_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("CreateSomaticPanelOfNormals")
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
        interval_filtering_vcf_writer::Mode,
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
        "org.broadinstitute.hellbender.tools.walkers.mutect.CreateSomaticPanelOfNormals";
    const MIN_SAMPLE_COUNT_LONG_NAME: &str = "min-sample-count";
    const MAX_GERMLINE_PROBABILITY_LONG_NAME: &str = "max-germline-probability";
    const FRACTION_INFO_FIELD: &str = "FRACTION";
    const BETA_SHAPE_INFO_FIELD: &str = "BETA";
    const GERMLINE_RESOURCE: &str = "germline-resource";
    const ARTIFACT_PRIOR: f64 = 0.001;
    const NEGLIGIBLE_ALLELE_FREQUENCY: f64 = 1e-8;
    const OBJECTIVE: &str = "org/biocodecommons/rugatk/bridge/PanelLogLikelihood";
    use crate::{
        beta_binomial_distribution::BetaBinomialDistribution as Distribution,
        beta_distribution_shape::BetaDistributionShape,
        contamination_math::stream_sum,
        feature_data_source::IndexedFeatureSource,
        math_utils::{binomialProbability, square, BinomialMethods},
        reference_types::Failure,
    };
    use std::cell::RefCell;
    fn log_choose(env: &mut JNIEnv, n: i32, k: i32) -> jni::errors::Result<f64> {
        env.call_static_method(
            "org/apache/commons/math3/util/CombinatoricsUtils",
            "binomialCoefficientLog",
            "(II)D",
            &[n.into(), k.into()],
        )?
        .d()
    }
    fn log_beta(env: &mut JNIEnv, a: f64, b: f64) -> jni::errors::Result<f64> {
        env.call_static_method(
            "org/apache/commons/math3/special/Beta",
            "logBeta",
            "(DD)D",
            &[a.into(), b.into()],
        )?
        .d()
    }
    // The synchronous Commons Math callback evaluates each distinct pair once,
    // but sums the likelihoods in the original genotype order.
    struct Likelihood {
        baseAlpha: f64,
        baseBeta: f64,
        pairs: Vec<(i32, i32, f64)>,
        order: Vec<usize>,
    }
    impl Likelihood {
        fn value(&self, env: &mut JNIEnv, s: f64) -> jni::errors::Result<f64> {
            let (alpha, beta) = (self.baseAlpha * s, self.baseBeta * s);
            let prior = log_beta(env, alpha, beta)?;
            let mut values = Vec::with_capacity(self.pairs.len());
            for &(k, r, coefficient) in &self.pairs {
                values.push(if r < 0 {
                    f64::NEG_INFINITY
                } else {
                    let posterior =
                        log_beta(env, Distribution::alpha_at(k, alpha), f64::from(r) + beta)?;
                    Distribution::from_log_terms(coefficient, posterior, prior)
                });
            }
            Ok(stream_sum(self.order.iter().map(|&i| values[i])))
        }
    }
    thread_local! {static CURRENT: RefCell<Option<Likelihood>>= const{RefCell::new(None)};}
    extern "system" fn value(mut env: JNIEnv, _this: JObject, s: f64) -> f64 {
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            CURRENT.with_borrow(|l| l.as_ref().expect("active optimizer").value(&mut env, s))
        })) {
            Ok(Ok(x)) => x,
            _ => {
                if !env.exception_check().unwrap_or(true) {
                    let _ = env.throw_new(
                        "java/lang/IllegalStateException",
                        "Failed to evaluate panel likelihood",
                    );
                }
                f64::NAN
            }
        }
    }
    fn register(env: &mut JNIEnv) -> HtsResult<()> {
        let loader = env
            .call_static_method(
                "java/lang/ClassLoader",
                "getSystemClassLoader",
                "()Ljava/lang/ClassLoader;",
                &[],
            )?
            .l()?;
        let class = env.define_class(
            OBJECTIVE,
            &loader,
            include_bytes!(concat!(env!("OUT_DIR"), "/PanelLogLikelihood.class")),
        )?;
        env.register_native_methods(
            class,
            &[jni::NativeMethod {
                name: "value".into(),
                sig: "(D)D".into(),
                fn_ptr: value as *mut std::ffi::c_void,
            }],
        )?;
        Ok(())
    }
    fn validate_counts(n: i32, k: i32) -> HtsResult<()> {
        if n < 0 {
            return Err(Failure(3,"java.lang.IllegalArgumentException: number of trials must be greater than (or equal to) zero.".into()));
        }
        if k < 0 {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Number of successes must be greater than or equal to zero.".into()));
        }
        Ok(())
    }
    fn fitBeta(
        env: &mut JNIEnv,
        altAndRefCounts: &[(i32, i32)],
    ) -> HtsResult<BetaDistributionShape> {
        let (alt, reference) = altAndRefCounts
            .iter()
            .fold((0i32, 0i32), |(a, r), &(k, b)| {
                (a.wrapping_add(k), r.wrapping_add(b))
            });
        let denominator = f64::from(alt.min(reference).wrapping_add(1));
        let baseAlpha = (f64::from(alt) + 1.) / denominator;
        let baseBeta = (f64::from(reference) + 1.) / denominator;
        let mut pairs = Vec::new();
        let mut order = Vec::with_capacity(altAndRefCounts.len());
        let mut index = std::collections::HashMap::new();
        for &(k, r) in altAndRefCounts {
            let i = pairs.len();
            let position = *index.entry((k, r)).or_insert(i);
            if i == position {
                let n = k.wrapping_add(r);
                validate_counts(n, k)?;
                pairs.push((
                    k,
                    r,
                    if k > n {
                        f64::NEG_INFINITY
                    } else {
                        log_choose(env, n, k)?
                    },
                ));
            }
            order.push(position);
        }
        CURRENT.set(Some(Likelihood {
            baseAlpha,
            baseBeta,
            pairs,
            order,
        }));
        let result = crate::optimization_utils::max_with_objective(
            env, OBJECTIVE, 0.01, 100., 1., 0.01, 0.1, 100,
        );
        CURRENT.set(None);
        let scale = result?.0;
        BetaDistributionShape::new(baseAlpha * scale, baseBeta * scale)
    }
    fn germlineProbability(env: &mut JNIEnv, af: f64, k: i32, n: i32) -> HtsResult<f64> {
        if af < NEGLIGIBLE_ALLELE_FREQUENCY || af > 1. {
            return Ok(0.);
        }
        let methods = BinomialMethods::resolve(env)?;
        let het = binomialProbability(env, &methods, n, k, 0.5)?;
        let hom = binomialProbability(env, &methods, n, k, 0.98)?;
        validate_counts(n, k)?;
        let distribution = Distribution {
            alpha: 1.,
            beta: 7.,
            n,
        };
        let log = distribution.logProbability(k, env, log_choose, log_beta)?;
        let artifact = env
            .call_static_method("java/lang/Math", "exp", "(D)D", &[log.into()])?
            .d()?;
        let germline = af * (1. - af) * 2. * het + square(af) * hom;
        let total = germline + ARTIFACT_PRIOR * artifact;
        if total.is_nan() {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Values in probability array sum to a negative number NaN".into()));
        }
        Ok(if total < 0. { 0. } else { germline / total })
    }
    fn hasArtifact(env: &mut JNIEnv, af: f64, k: i32, n: i32, maximum: f64) -> HtsResult<bool> {
        Ok(k != 0 && germlineProbability(env, af, k, n)? < maximum)
    }
    fn altCount(ad: &[i32]) -> i32 {
        ad[1..].iter().copied().fold(0i32, i32::wrapping_add)
    }
    fn germlineAF(
        env: &mut JNIEnv,
        context: crate::feature_context::FeatureContext<'_>,
    ) -> HtsResult<f64> {
        let Some(vc) = context.getValues(env)?.next() else {
            return Ok(0.);
        };
        let key = env.new_string("AF")?;
        let list = env
            .call_method(
                vc.as_obj(),
                "getAttributeAsList",
                "(Ljava/lang/String;)Ljava/util/List;",
                &[(&key).into()],
            )?
            .l()?;
        let mut af = Vec::new();
        for i in 0..env.call_method(&list, "size", "()I", &[])?.i()? {
            let x = env
                .call_method(&list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            af.push(if x.is_null() {
                0.
            } else if env.is_instance_of(&x, "java/lang/Number")? {
                env.call_method(&x, "doubleValue", "()D", &[])?.d()?
            } else if crate::reference_types::text(env, &x, "toString")? == "." {
                0.
            } else {
                env.call_static_method(
                    "java/lang/Double",
                    "parseDouble",
                    "(Ljava/lang/String;)D",
                    &[(&x).into()],
                )?
                .d()?
            });
        }
        Ok(stream_sum(af))
    }
    struct CreateSomaticPanelOfNormals<'a> {
        userOutputVariantIntervalFilteringMode: Mode,
        intervals: &'a crate::interval_argument_collection::IntervalArgumentCollection,

        genomicsDBOptions: crate::feature_data_source::GenomicsDBOptions<'a>,
        minSampleCount: i32,
        maxGermlineProbability: f64,
        numSamples: i32,
        germlineResource: Option<&'a mut IndexedFeatureSource>,
        commandLine: String,
        outputVcf: &'a str,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        dictionary: Option<GlobalRef>,
        progress: crate::progress_meter::ProgressMeter,
        vcfWriter: Option<Box<dyn VariantContextWriter>>,
        options: WriterArguments,
    }
    impl CreateSomaticPanelOfNormals<'_> {
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut w) = self.vcfWriter.take() {
                w.close(env)?;
            }
            Ok(())
        }
    }
    impl VariantWalker for CreateSomaticPanelOfNormals<'_> {
        fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
            Some(self.genomicsDBOptions)
        }
        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
        }

        fn secondaryDictionaries(&self) -> Vec<GlobalRef> {
            self.germlineResource
                .as_ref()
                .and_then(|s| s.dict.clone())
                .into_iter()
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

            register(env)?;
            let defaults = crate::gatk_tool::getDefaultToolVCFHeaderLines(
                env,
                self.options.addOutputVCFCommandLine,
                "CreateSomaticPanelOfNormals",
                &self.commandLine,
            )?;
            let lines = env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[(&defaults).into()],
            )?;
            let ty = env
                .get_static_field(
                    "htsjdk/variant/vcf/VCFHeaderLineType",
                    "Float",
                    "Lhtsjdk/variant/vcf/VCFHeaderLineType;",
                )?
                .l()?;
            for (name, count, desc) in [
                (
                    FRACTION_INFO_FIELD,
                    1,
                    "Fraction of samples exhibiting artifact",
                ),
                (
                    BETA_SHAPE_INFO_FIELD,
                    2,
                    "Beta distribution parameters to fit artifact allele fractions",
                ),
            ] {
                let key = env.new_string(name)?;
                let description = env.new_string(desc)?;
                let line=env.new_object("htsjdk/variant/vcf/VCFInfoHeaderLine","(Ljava/lang/String;ILhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",&[(&key).into(),count.into(),(&ty).into(),(&description).into()])?;
                env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
            }
            let samples = env
                .call_method(header, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                .l()?;
            let key = env.new_string("normal_sample")?;
            self.numSamples = env
                .call_method(header, "getNGenotypeSamples", "()I", &[])?
                .i()?;
            for i in 0..self.numSamples {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let sample = env
                        .call_method(&samples, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                        .l()?;
                    let line = env.new_object(
                        "htsjdk/variant/vcf/VCFHeaderLine",
                        "(Ljava/lang/String;Ljava/lang/String;)V",
                        &[(&key).into(), (&sample).into()],
                    )?;
                    env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
                    Ok(())
                })?;
            }
            let out = crate::io_utils::getPath(env, self.outputVcf)?;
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
            let output = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;)V",
                &[(&lines).into()],
            )?;
            let seq = env
                .call_method(
                    header,
                    "getSequenceDictionary",
                    "()Lhtsjdk/samtools/SAMSequenceDictionary;",
                    &[],
                )?
                .l()?;
            env.call_method(
                &output,
                "setSequenceDictionary",
                "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                &[(&seq).into()],
            )?;
            self.vcfWriter
                .as_mut()
                .expect("opened writer")
                .writeHeader(env, &output)?;
            self.progress.start(env)
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            self.apply_variant(env, vc, loc)?;
            self.progress.update(env, |_| {
                Ok(Some((loc.getContig().to_owned(), loc.getStart())))
            })
        }
    }

    impl CreateSomaticPanelOfNormals<'_> {
        fn onTraversalSuccess(&self) -> &'static str {
            "SUCCESS"
        }
        fn apply_variant(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            loc: &SimpleInterval,
        ) -> HtsResult<()> {
            let count = env.call_method(vc, "getNAlleles", "()I", &[])?.i()?;
            if count == 1 {
                return Ok(());
            }
            if count == 2 {
                let alt = env
                    .call_method(
                        vc,
                        "getAlternateAllele",
                        "(I)Lhtsjdk/variant/variantcontext/Allele;",
                        &[0.into()],
                    )?
                    .l()?;
                let span = env
                    .get_static_field(
                        "htsjdk/variant/variantcontext/Allele",
                        "SPAN_DEL",
                        "Lhtsjdk/variant/variantcontext/Allele;",
                    )?
                    .l()?;
                if env
                    .call_method(
                        alt,
                        "basesMatch",
                        "(Lhtsjdk/variant/variantcontext/Allele;)Z",
                        &[(&span).into()],
                    )?
                    .z()?
                {
                    return Ok(());
                }
            }
            let context = crate::feature_context::FeatureContext::new(
                self.germlineResource.as_deref_mut(),
                Some(loc),
            );
            let af = germlineAF(env, context)?;
            let genotypes = env
                .call_method(
                    vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[],
                )?
                .l()?;
            let mut selected = 0;
            let mut pairs = Vec::new();
            for i in 0..env.call_method(&genotypes, "size", "()I", &[])?.i()? {
                env.with_local_frame(12,|env|->HtsResult<()>{
let g=env.call_method(&genotypes,"get","(I)Lhtsjdk/variant/variantcontext/Genotype;",&[i.into()])?.l()?;
if count>2{selected+=1;}
if env.call_method(&g,"hasAD","()Z",&[])?.z()?{
let ad=JIntArray::from(env.call_method(&g,"getAD","()[I",&[])?.l()?);
let mut values=vec![0;env.get_array_length(&ad)? as usize];
env.get_int_array_region(&ad,0,&mut values)?;
let Some(&r)=values.first() else{return Err(Failure(3,"java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into()));};
let k=altCount(&values);
if count==2{
if !hasArtifact(env,af,k,k.wrapping_add(r),self.maxGermlineProbability)?{return Ok(());}
selected+=1;
}
pairs.push((k,r));
}
Ok(())
})?;
            }
            if selected < self.minSampleCount {
                return Ok(());
            }
            let fraction = f64::from(selected) / f64::from(self.numSamples);
            let beta = fitBeta(env, &pairs)?;
            let source = env
                .call_method(vc, "getSource", "()Ljava/lang/String;", &[])?
                .l()?;
            let contig = env
                .call_method(vc, "getContig", "()Ljava/lang/String;", &[])?
                .l()?;
            let alleles = env
                .call_method(vc, "getAlleles", "()Ljava/util/List;", &[])?
                .l()?;
            let builder = env.new_object(
                "htsjdk/variant/variantcontext/VariantContextBuilder",
                "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
                &[
                    (&source).into(),
                    (&contig).into(),
                    i64::from(loc.getStart()).into(),
                    i64::from(loc.getEnd()).into(),
                    (&alleles).into(),
                ],
            )?;
            let f = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[fraction.into()],
                )?
                .l()?;
            let shape = env.new_double_array(2)?;
            env.set_double_array_region(&shape, 0, &[beta.getAlpha(), beta.getBeta()])?;
            for (name, x) in [
                (FRACTION_INFO_FIELD, &f),
                (BETA_SHAPE_INFO_FIELD, shape.as_ref()),
            ] {
                let key = env.new_string(name)?;
                env.call_method(&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&key).into(),x.into()])?;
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
                .expect("opened writer")
                .add(env, &result)
        }
    }
    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        use crate::variant_walker_base::writer_arguments::{self, field};
        let mut specific = vec![
            field(
                MIN_SAMPLE_COUNT_LONG_NAME,
                "",
                "Integer",
                false,
                Some("2"),
                None,
            ),
            writer_arguments::required_field("output", "O", "String"),
            field(GERMLINE_RESOURCE, "", "FeatureInput", false, None, None),
            field(
                MAX_GERMLINE_PROBABILITY_LONG_NAME,
                "",
                "Double",
                false,
                Some("0.5"),
                None,
            ),
        ];
        specific.extend(crate::genomicsdb_argument_collection::FIELDS);
        writer_arguments::run(
            env,
            args,
            conditional,
            "CreateSomaticPanelOfNormals",
            OWNER,
            &specific,
            |env, ctx| {
                let opts = ctx.options;

                let maximum = match ctx.parsed.one(MAX_GERMLINE_PROBABILITY_LONG_NAME) {
                    Some(value) => {
                        let raw = env.new_string(value)?;
                        env.call_static_method(
                            "java/lang/Double",
                            "parseDouble",
                            "(Ljava/lang/String;)D",
                            &[(&raw).into()],
                        )?
                        .d()?
                    }
                    None => 0.5,
                };
                let genomicsDBOptions = crate::feature_data_source::GenomicsDBOptions::withArguments(
                    opts.reference.as_deref(),
                    crate::genomicsdb_argument_collection::GenomicsDBArgumentCollection::parseArguments(
                        env, ctx.parsed,
                    )?,
                )?;
                let mut resource = ctx
                    .parsed
                    .one(GERMLINE_RESOURCE)
                    .map(|path| {
                        IndexedFeatureSource::openWithOptions(
                            env,
                            crate::feature_input::FeatureInput::from_argument(
                                path,
                                ctx.parsed.tag(GERMLINE_RESOURCE, 0),
                            ),
                            genomicsDBOptions,
                        )
                    })
                    .transpose()?;
                let result = (|| -> HtsResult<()> {
                    let mut tool = CreateSomaticPanelOfNormals {
                        genomicsDBOptions,
                        minSampleCount: ctx
                            .parsed
                            .integer(env, MIN_SAMPLE_COUNT_LONG_NAME)?
                            .unwrap_or(2),
                        maxGermlineProbability: maximum,
                        numSamples: 0,
                        commandLine: ctx.command.clone(),
                        germlineResource: resource.as_mut(),
                        outputVcf: ctx
                            .parsed
                            .one("output")
                            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?,
                        userOutputVariantIntervalFilteringMode: ctx.mode,
                        intervals: &opts.intervals,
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

                    result?;
                    let value = tool.onTraversalSuccess();
                    close?;
                    println!("Tool returned:\n{value}");
                    Ok(())
                })()
                .map_err(|e| crate::reference_types::pending(env, e));
                if let Some(r) = resource {
                    let close = env
                        .call_method(r.reader.as_obj(), "close", "()V", &[])
                        .map(|_| ())
                        .map_err(|e| crate::reference_types::pending(env, e.into()));
                    return result.and(close);
                }
                result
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
                    "CreateSomaticPanelOfNormals",
                    failure,
                    conditional,
                )
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
