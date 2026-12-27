//! Native, local training and recalibration tables for VariantRecalibrator.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::isSpanningDeletion,
    multi_variant_data_source_native::{describe, MultiVariantDataSource},
    queryname_sam::exception,
    training_set::TrainingSet,
    tranche::native::{tranchesString, vqslodTranchesString},
    tranche_manager::{findTranches, findVQSLODTranches},
    truth_sensitivity_tranche::TruthSensitivityTranche,
    variant_data_manager::{checkVariationClass, VariantDataManager},
    variant_datum::VariantDatum,
    variant_recalibration_utils::addVQSRStandardHeaderLines,
    variant_recalibrator_argument_collection::{
        Mode, VariantRecalibratorArgumentCollection as Settings,
    },
    variant_recalibrator_engine::{
        calculateWorstPerformingAnnotation, evaluateData, generateModel, log10, pow10,
    },
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    variant::{
        variantcontext::{writer::VariantContextWriter, VariantContext},
        vcf::VCFHeader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{
    lang::{double, integer, j_str::JStr},
    util::random::Random,
};
use std::{ffi::OsStr, fs::File, io::Write, process::ExitCode};
#[path = "VariantRecalibrator/model.rs"]
mod model;
#[path = "VariantRecalibrator/visualization.rs"]
mod visualization;
use model::{saveModelReport, InputModel};
const TOOL: &str = "VariantRecalibrator";
const TRUTH: &str = "truth-sensitivity-tranche";
const SCORE: &str = "vqslod-tranche";
const SAMPLE: &str = "sample-every-Nth-variant";
const AS: &str = "use-allele-specific-annotations";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("variant", "V", false, true).required().taggable(),
    Spec::new("mode", "mode", false, false),
    Spec::new(AS, "AS", true, false),
    Spec::new("max-gaussians", "", false, false),
    Spec::new("max-negative-gaussians", "", false, false),
    Spec::new("max-iterations", "", false, false),
    Spec::new("k-means-iterations", "", false, false),
    Spec::new("standard-deviation-threshold", "std", false, false),
    Spec::new("shrinkage", "", false, false),
    Spec::new("dirichlet", "", false, false),
    Spec::new("prior-counts", "", false, false),
    Spec::new("maximum-training-variants", "", false, false),
    Spec::new("minimum-bad-variants", "", false, false),
    Spec::new("bad-lod-score-cutoff", "bad-lod-cutoff", false, false),
    Spec::new("mq-cap-for-logit-jitter-transform", "mq-cap", false, false),
    Spec::new("mq-jitter", "", false, false),
    Spec::new("debug-stdev-thresholding", "", true, false),
    Spec::new("aggregate", "aggregate", false, true).taggable(),
    Spec::new("resource", "", false, true).required().taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("tranches-file", "", false, false).required(),
    Spec::new("target-titv", "titv", false, false),
    Spec::new("use-annotation", "an", false, true).required(),
    Spec::new(TRUTH, "tranche", false, true),
    Spec::new("ignore-filter", "", false, true),
    Spec::new("ignore-all-filters", "", true, false),
    Spec::new("rscript-file", "", false, false),
    Spec::new("output-model", "", false, false),
    Spec::new("input-model", "", false, false),
    Spec::new(SAMPLE, "sample-every", false, false),
    Spec::new("output-tranches-for-scatter", "", true, false),
    Spec::new(SCORE, "", false, true),
    Spec::new("replicate", "replicate", false, false),
    Spec::new("max-attempts", "", false, false),
    Spec::new("dont-run-rscript", "", true, false),
    Spec::new("trust-all-polymorphic", "", true, false),
];

fn decimal(key: &str, value: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(value)).map_err(|_|Failure(1,format!(
        "Argument {key} has a bad value: {value}. Failure constructing 'Double' from the string '{value}'.")))
}
fn int(args: &ParsedArguments<'_>, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map_or(Ok(default),|v|integer::parseInt(&JStr::from(v)).map_err(|_|Failure(1,format!(
        "Argument {key} has a bad value: {v}. Failure constructing 'Integer' from the string '{v}'."))))
}
fn numbers(args: &ParsedArguments<'_>, key: &str) -> HtsResult<Vec<f64>> {
    if args.has(key) {
        return args.values(key).iter().map(|s| decimal(key, s)).collect();
    }
    if key == TRUTH {
        return Ok(vec![100., 99.9, 99., 90.]);
    }
    // Repeated subtraction in the Java constructor is observable both in
    // the command-line header and in the thresholds used for scatter.
    let mut result = Vec::with_capacity(1104);
    for (mut x, end, step) in [(10., 5., 0.1), (5., -5., 0.01), (-5., -10., 0.1)] {
        while x > end {
            result.push(x);
            x -= step;
        }
    }
    Ok(result)
}
fn settings(args: &ParsedArguments<'_>) -> HtsResult<Settings> {
    let mode = args.get("mode").unwrap_or("SNP");
    let number = |k: &str, d: f64| args.get(k).map_or(Ok(d), |v| decimal(k, v));
    Ok(Settings{
        MODE:Mode::valueOf(mode).ok_or_else(||Failure(1,format!("Argument mode has a bad value: {mode}. '{mode}' is not a valid value for Mode. Allowed values are Possible values: {{SNP, INDEL, BOTH}} ")))?,
        useASannotations:enabled(args,AS,false),
        MAX_GAUSSIANS:int(args,"max-gaussians",8)?,
        MAX_GAUSSIANS_FOR_NEGATIVE_MODEL:int(args,"max-negative-gaussians",2)?,
        MAX_ITERATIONS:int(args,"max-iterations",150)?,
        NUM_KMEANS_ITERATIONS:int(args,"k-means-iterations",100)?,
        STD_THRESHOLD:number("standard-deviation-threshold",10.)?,
        SHRINKAGE:number("shrinkage",1.)?,
        DIRICHLET_PARAMETER:number("dirichlet",0.001)?,
        PRIOR_COUNTS:number("prior-counts",20.)?,
        MAX_NUM_TRAINING_DATA:int(args,"maximum-training-variants",2500000)?,
        MIN_NUM_BAD_VARIANTS:int(args,"minimum-bad-variants",1000)?,
        BAD_LOD_CUTOFF:number("bad-lod-score-cutoff",-5.)?,
        MQ_CAP:int(args,"mq-cap-for-logit-jitter-transform",0)?,
        MQ_JITTER:number("mq-jitter",0.05)?,
        debugStdevThresholding:enabled(args,"debug-stdev-thresholding",false),
    })
}

struct VariantRecalibrator<'a> {
    cfg: Settings,
    dataManager: VariantDataManager,
    rscript: Option<&'a str>,
    rScriptExecutor: Option<crate::r_script_executor::RScriptExecutor>,
    tranchesFile: &'a std::path::Path,
    targetTiTv: f64,
    tmp: Option<&'a std::path::Path>,
    random: Random,
    truth: Vec<f64>,
    scores: Vec<f64>,
    scatter: bool,
    trust: bool,
    ignore: bool,
    ignored: &'a [String],
    sampleMod: i32,
    maxAttempts: i32,
    inputModel: Option<InputModel>,
    outputModel: Option<&'a str>,
}
impl VariantRecalibrator<'_> {
    fn onTraversalStart(
        &mut self,
        args: &ParsedArguments<'_>,
        source: &VariantWalkerBase,
    ) -> HtsResult<VCFHeader> {
        for tag in args.tags("resource") {
            self.dataManager
                .trainingSets
                .push(TrainingSet::new(tag.as_deref())?);
        }
        for (name, found) in [
            (
                "training",
                self.dataManager.trainingSets.iter().any(|s| s.isTraining),
            ),
            (
                "truth",
                self.dataManager.trainingSets.iter().any(|s| s.isTruth),
            ),
        ] {
            if !found {
                return Err(Failure(1,format!("No {name} set found! Please provide sets of known polymorphic loci marked with the {name}=true feature input tag. For example, -resource hapmap,VCF,known=false,training=true,truth=true,prior=12.0 hapmapFile.vcf")));
            }
        }
        if let Some(path) = args.get("input-model") {
            self.inputModel = Some(InputModel::load(path, &mut self.dataManager)?);
        }
        let mut lines = Vec::new();
        if enabled(args, "add-output-vcf-command-line", true) {
            let mut declarations = vec![
                ("mode", Some("SNP")),
                (AS, Some("false")),
                ("max-gaussians", Some("8")),
                ("max-negative-gaussians", Some("2")),
                ("max-iterations", Some("150")),
                ("k-means-iterations", Some("100")),
                ("standard-deviation-threshold", Some("10.0")),
                ("shrinkage", Some("1.0")),
                ("dirichlet", Some("0.001")),
                ("prior-counts", Some("20.0")),
                ("maximum-training-variants", Some("2500000")),
                ("minimum-bad-variants", Some("1000")),
                ("bad-lod-score-cutoff", Some("-5.0")),
                ("mq-cap-for-logit-jitter-transform", Some("0")),
                ("mq-jitter", Some("0.05")),
                ("debug-stdev-thresholding", Some("false")),
                ("aggregate", None),
                ("resource", None),
                ("output", None),
                ("tranches-file", None),
                ("target-titv", Some("2.15")),
                ("use-annotation", None),
            ];
            let defaults = |key: &str, list: &[f64]| {
                if args.has(key) {
                    Vec::new()
                } else {
                    list.iter()
                        .map(|&v| double::toString(v))
                        .collect::<Vec<_>>()
                }
            };
            let truth = defaults(TRUTH, &self.truth);
            let scores = defaults(SCORE, &self.scores);
            for (key, numbers) in [(TRUTH, &truth), (SCORE, &scores)] {
                if key == SCORE {
                    declarations.extend([
                        ("ignore-filter", None),
                        ("ignore-all-filters", Some("false")),
                        ("rscript-file", None),
                        ("output-model", None),
                        ("input-model", None),
                        (SAMPLE, Some("1")),
                        ("output-tranches-for-scatter", Some("false")),
                    ]);
                }
                if args.has(key) {
                    declarations.push((key, None))
                } else {
                    declarations.extend(numbers.iter().map(|s| (key, Some(s.as_str()))))
                }
            }
            declarations.extend([
                ("replicate", Some("200")),
                ("max-attempts", Some("1")),
                ("dont-run-rscript", Some("false")),
                ("trust-all-polymorphic", Some("false")),
            ]);
            getDefaultToolVCFHeaderLines(&mut lines, args, TOOL, &declarations)?;
        }
        addVQSRStandardHeaderLines(&mut lines)?;
        if let Some(dictionary) = source.getBestAvailableSequenceDictionary() {
            let path = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
            lines = crate::vcf_utils_native::updateHeaderContigLines(
                lines, path.as_ref(), dictionary, true,
            )?;
        }
        Ok(VCFHeader::fromMetaData(lines))
    }

    fn addDatum(
        &mut self,
        vc: &VariantContext,
        context: Option<&VariantContext>,
        index: Option<usize>,
        resources: &mut [FeatureDataSource],
    ) -> HtsResult<()> {
        let mut d = VariantDatum {
            isAggregate: context.is_some(),
            contig: vc.getContig().to_owned(),
            start: vc.getStart(),
            end: vc.getEnd(),
            alleles: index.map(|i| {
                [
                    vc.getReference().clone(),
                    vc.getAlternateAlleles()[i].clone(),
                ]
            }),
            isSNP: vc.isSNP() && vc.isBiallelic(),
            ..Default::default()
        };
        self.dataManager
            .decodeAnnotations(&mut d, vc, index, &self.cfg, &mut self.random)?;
        if d.isSNP {
            d.isTransition = matches!(
                (
                    vc.getReference().getBases(),
                    vc.getAlternateAlleles()[0].getBases()
                ),
                (b"A", b"G") | (b"G", b"A") | (b"C", b"T") | (b"T", b"C")
            );
        }
        self.dataManager.parseTrainingSets(
            &mut d,
            vc,
            context.unwrap_or(vc),
            resources,
            self.trust,
        )?;
        let probability = 1.0 - pow10(d.prior / -10.0);
        d.prior = log10(probability) - log10(1. - probability);
        self.dataManager.data.push(d);
        Ok(())
    }

    fn addVariantDatum(
        &mut self,
        vc: &VariantContext,
        context: Option<&VariantContext>,
        resources: &mut [FeatureDataSource],
    ) -> HtsResult<()> {
        if !self.ignore
            && vc.isFiltered()
            && !vc.getFilters().iter().all(|s| self.ignored.contains(s))
        {
            return Ok(());
        }
        if self.cfg.useASannotations {
            for (i, alt) in vc.getAlternateAlleles().iter().enumerate() {
                if !isSpanningDeletion(alt) && checkVariationClass(vc, Some(alt), self.cfg.MODE) {
                    self.addDatum(vc, context, Some(i), resources)?;
                }
            }
        } else if checkVariationClass(vc, None, self.cfg.MODE) {
            self.addDatum(vc, context, None, resources)?;
        }
        Ok(())
    }

    fn consumeQueuedVariants(
        &mut self,
        queue: &mut Vec<VariantContext>,
        aggregate: &mut [FeatureDataSource],
        resources: &mut [FeatureDataSource],
    ) -> HtsResult<()> {
        for vc in queue.iter() {
            self.addVariantDatum(vc, None, resources)?;
        }
        if !aggregate.is_empty() {
            let context = queue.first().ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            for source in aggregate {
                for other in source.getValues(
                    context.getContig(),
                    context.getStart(),
                    context.getEnd(),
                    crate::variant_walker_base_native::DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
                )? {
                    if other.getStart() == context.getStart() {
                        self.addVariantDatum(other, Some(context), resources)?;
                    }
                }
            }
        }
        queue.clear();
        Ok(())
    }
    fn fit(
        &mut self,
        source: &VariantWalkerBase,
        writer: &mut dyn VariantContextWriter,
        tranches: &mut File,
    ) -> HtsResult<()> {
        let m = &mut self.dataManager;
        let cfg = &self.cfg;
        let random = &mut self.random;
        m.normalizeData(
            cfg,
            random,
            self.inputModel.as_ref().map(|m| m.order.as_slice()),
        )?;
        let mut positive = m.getTrainingData(cfg, random)?;
        let mut good = if let Some(input) = &self.inputModel {
            input.GMMFromTables(true)?
        } else {
            generateModel(&m.data, &positive, cfg.MAX_GAUSSIANS, cfg, random)?
        };
        if !evaluateData(&mut m.data, &mut good, false, random)? && self.inputModel.is_none() {
            if let Some(path) = self.outputModel {
                saveModelReport(path, m, &good, None)?;
            }
            return Err(user("Positive training model failed to converge.  One or more annotations (usually MQ) may have insufficient variance.  Please consider lowering the maximum number of Gaussians allowed for use in the model (via --max-gaussians 4, for example)."));
        }
        let mut negative = m.selectWorstVariants(cfg);
        let mut bad = if let Some(input) = &self.inputModel {
            input.GMMFromTables(false)?
        } else {
            generateModel(
                &m.data,
                &negative,
                cfg.MAX_GAUSSIANS.min(cfg.MAX_GAUSSIANS_FOR_NEGATIVE_MODEL),
                cfg,
                random,
            )?
        };
        let dropped = self.rscript.map(|_| visualization::beforeDrop(&mut m.data));
        m.dropAggregateData();
        // GATK checks failedToConverge before, not after, the contrastive pass.
        evaluateData(&mut m.data, &mut bad, true, random)?;
        if let Some(path) = self.outputModel {
            saveModelReport(path, m, &good, Some(&bad))?;
        }
        calculateWorstPerformingAnnotation(&mut m.data, &mut good, &mut bad)?;
        let projection = dropped
            .map(|dropped| {
                visualization::Projection::prepare(
                    &m.data,
                    &dropped,
                    &mut positive,
                    &mut negative,
                    random,
                )
            })
            .transpose()?;
        let (header, rows) = if self.scatter {
            let mut rows = findVQSLODTranches(&mut m.data, &self.scores);
            ("# Variant quality score tranches file\n# Version number 6\nrequestedVQSLOD,numKnown,numNovel,knownTiTv,novelTiTv,minVQSLod,filterName,model,accessibleTruthSites,callsAtTruthSites,truthSensitivity\n",vqslodTranchesString(&mut rows,cfg.MODE))
        } else {
            let mut rows = findTranches(&mut m.data, &self.truth)?;
            (
                TruthSensitivityTranche::printHeader(),
                tranchesString(&mut rows, cfg.MODE),
            )
        };
        tranches
            .write_all(header.as_bytes())
            .and_then(|_| tranches.write_all(rows.as_bytes()))
            .map_err(internal)?;
        m.writeOutRecalibrationTable(writer, source.getBestAvailableSequenceDictionary())?;
        if let Some((path, projection)) = self.rscript.zip(projection) {
            projection.createVisualizationScript(path, m, &mut good, &mut bad, random)?;
            if let Some(executor) = &mut self.rScriptExecutor {
                visualization::runScript(path, m, self.tmp)?;
                if cfg.MODE != Mode::INDEL && !self.scatter {
                    visualization::plotTranches(
                        executor, self.tranchesFile, self.targetTiTv, self.tmp,
                    )?;
                }
            }
        }
        Ok(())
    }
    fn onTraversalSuccess(
        &mut self,
        source: &VariantWalkerBase,
        writer: &mut dyn VariantContextWriter,
        tranches: &mut File,
    ) -> HtsResult<bool> {
        // On retry Java retains the existing data, output and random state.
        for attempt in 1..=self.maxAttempts {
            match self.fit(source,writer,tranches){
                Ok(())=>return Ok(true),
                Err(e) if attempt==self.maxAttempts=>return Err(e),
                Err(e) => {
                    if crate::command_line_program_native::infoEnabled() {
                        let message = e.1.strip_prefix(
                            "org.broadinstitute.hellbender.utils.R.RScriptExecutorException: "
                        ).unwrap_or(&e.1);
                        eprintln!("Exception occurred on attempt {attempt} of {}. Trying again. Message was: '{message}'", self.maxAttempts);
                    }
                }
            }
        }
        Ok(false)
    }
}
fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let path = args.get("tranches-file").unwrap();
    let mut tool = VariantRecalibrator {
        inputModel: None,
        rscript: args.get("rscript-file"),
        rScriptExecutor: None,
        tranchesFile: std::path::Path::new(path),
        targetTiTv: args.get("target-titv").map_or(Ok(2.15), |v| decimal("target-titv", v))?,
        tmp: args.get("tmp-dir").map(std::path::Path::new),
        outputModel: args.get("output-model"),
        cfg: settings(args)?,
        dataManager: VariantDataManager::new(args.values("use-annotation")),
        random: Random::new(47382911),
        truth: numbers(args, TRUTH)?,
        scores: numbers(args, SCORE)?,
        scatter: enabled(args, "output-tranches-for-scatter", false),
        trust: enabled(args, "trust-all-polymorphic", false),
        ignore: enabled(args, "ignore-all-filters", false),
        ignored: args.values("ignore-filter"),
        sampleMod: int(args, SAMPLE, 1)?,
        maxAttempts: int(args, "max-attempts", 1)?,
    };
    let replicate = int(args, "replicate", 200)?;
    let mut resources = Vec::new();
    let mut source = VariantWalkerBase::newMulti(args, &mut resources)?;
    let (aggregate, training) = resources.split_at_mut(args.values("aggregate").len());
    let mut inputs = MultiVariantDataSource::new(args, &mut source)?;
    if tool.rscript.is_some() {
        tool.rScriptExecutor = visualization::initialize(enabled(args, "dont-run-rscript", false))?;
    }
    let mut tranches = File::create(path)
        .map_err(|e| user(format!("Couldn't write file {path}. Error was: {e}")))?;
    let header = tool.onTraversalStart(args, &source)?;
    // The index writer takes ownership of the sequence dictionary. VQSR
    // still needs the same contig order after traversal to sort the table.
    let sortDictionary = enabled(args, "create-output-variant-index", true)
        .then(|| source.getBestAvailableSequenceDictionary().cloned())
        .flatten();
    let mut writer = source.createWriter(args, args.get("output").unwrap(), false, true)?;
    if let Some(dict) = sortDictionary {
        source.installMergedDictionary(dict);
    }
    let status = (|| {
        writer.writeHeader(&header).map_err(writerError)?;
        for _ in 0..replicate.wrapping_mul(2) {
            tool.random.nextDouble();
        }
        let mut counter = 0i64;
        let mut queue = Vec::<VariantContext>::new();
        inputs.traverse(&mut source,|vc,name|{
            if queue.first().is_some_and(|v|v.getStart()!=vc.getStart()||v.getContig()!=vc.getContig()){
                tool.consumeQueuedVariants(&mut queue,aggregate,training).map_err(|e|
                        exception("org.broadinstitute.hellbender.exceptions.GATKException",format!(
                            "Exception thrown at {}:{} {}\nCaused by: {}",vc.getContig(),vc.getStart(),describe(&vc,name),e.1)))?;
            }
            if tool.sampleMod==0{return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",format!(
                    "Exception thrown at {}:{} {}\nCaused by: java.lang.ArithmeticException: / by zero",vc.getContig(),vc.getStart(),describe(&vc,name))))}
            if counter%i64::from(tool.sampleMod)==0{queue.push(vc)}
            counter+=1;
            Ok(())
        })?;
        tool.consumeQueuedVariants(&mut queue, aggregate, training)?;
        tool.onTraversalSuccess(&source, writer.as_mut(), &mut tranches)
    })();
    let closed = writer.close().map_err(writerError);
    let result = status?;
    closed?;
    inputs.close()?;
    source.close()?;
    println!("Tool returned:\n{result}");
    Ok(())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
