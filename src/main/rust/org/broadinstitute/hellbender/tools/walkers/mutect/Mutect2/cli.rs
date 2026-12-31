//! Native Mutect2 file command. The writer is opened once per traversal,
//! including for an empty interval, and is closed on both success and error.
use super::{
    driver::{drive, specs},
    RegionContext, Traversal,
};
use crate::{
    assembly_region_argument_collection::{integer, AssemblyRegionArgumentCollection},
    failure::{Failure, HtsResult},
    likelihood_engine_argument_collection_native::LikelihoodEngineArgumentCollection,
    m2_argument_collection::*,
    mutect2_engine::{makeVCFHeader, Mutect2Engine},
    mutect2_engine_native::ActivityEvaluator,
    mutect_read_threading_assembler_argument_collection::MutectReadThreadingAssemblerArgumentCollection as AssemblyArgs,
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, ReadLikelihoodOptions},
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    variant_walker_base_native::{enabled, getDefaultToolVCFHeaderLines, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::variantcontext::writer::VariantContextWriter,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, path::PathBuf, process::ExitCode};

use crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection as CallerArgs;
fn arguments() -> Vec<Spec<'static>> {
    let mut fields = specs();
    fields.push(Spec::new("graph-output", "graph", false, false));
    fields.push(Spec::new("kmer-size", "", false, true));
    for key in [
        "num-pruning-samples",
        "min-dangling-branch-length",
        "max-num-haplotypes-in-population",
        "min-pruning",
        "adaptive-pruning-initial-error-rate",
        "pruning-lod-threshold",
        "pruning-seeding-lod-threshold",
        "max-unpruned-variants",
        "num-matching-bases-in-dangling-end-to-recover",
        "error-correction-log-odds",
        "kmer-length-for-read-error-correction",
        "min-observations-for-kmer-to-be-solid",
    ] {
        fields.push(Spec::new(key, "", false, false));
    }
    for key in [
        "disable-adaptive-pruning",
        "linked-de-bruijn-graph",
        "disable-artificial-haplotype-recovery",
        "dont-increase-kmer-sizes-for-cycles",
        "allow-non-unique-kmers-in-ref",
        "recover-all-dangling-branches",
        "enable-legacy-graph-cycle-detection",
        "error-correct-reads",
    ] {
        fields.push(Spec::new(key, "", true, false));
    }
    fields.push(Spec::new(F1R2_TAR_GZ_NAME, "", false, false));
    fields.extend(crate::collect_f1r2_counts_argument_collection::CollectF1R2CountsArgumentCollection::OPTIONS);
    let mut output = crate::optional_text_output_argument_collection::OUTPUT;
    output.required = true;
    fields.push(output);
    for name in [
        "create-output-variant-index",
        "create-output-variant-md5",
        "sites-only-vcf-output",
        "lenient",
    ] {
        fields.push(Spec::new(name, "", true, false));
    }
    for &field in LikelihoodEngineArgumentCollection::ARGUMENTS {
        if matches!(
            field.name,
            "native-pair-hmm-use-double-precision"
                | "native-pair-hmm-threads"
                | "pair-hmm-implementation"
                | "pcr-indel-model"
                | "likelihood-calculation-engine"
                | "flow-hmm-engine-min-indel-adjust"
                | "flow-hmm-engine-flat-deletion-penatly"
                | "flow-hmm-engine-flat-insertion-penatly"
                | "dragstr-params-path"
                | "dont-use-dragstr-pair-hmm-scores"
                | "pair-hmm-results-file"
                | "pair-hmm-gap-continuation-penalty"
                | "base-quality-score-threshold"
                | "phred-scaled-global-read-mismapping-rate"
                | "disable-cap-base-qualities-to-map-quality"
                | "disable-symmetric-hmm-normalizing"
                | "enable-dynamic-read-disqualification-for-genotyping"
                | "dynamic-read-disqualification-threshold"
                | "expected-mismatch-rate-for-read-disqualification"
        ) {
            fields.push(field);
        }
    }
    fields.extend([
        Spec::new("bam-output", "bamout", false, false),
        Spec::new("bam-writer-type", "", false, false),
        Spec::new("create-output-bam-index", "OBI", true, false),
        Spec::new("create-output-bam-md5", "OBM", true, false),
    ]);
    for name in [
        crate::sharding_vcf_writer_native::MAX_VARIANTS_PER_SHARD,
        "smith-waterman",
    ] {
        if !fields.iter().any(|field| field.name == name) {
            fields.push(Spec::new(name, "", false, false));
        }
    }
    fields.extend(CallerArgs::smithWatermanArguments());
    fields.extend([
        Spec::new("flow-filter-alleles", "", true, false),
        Spec::new("flow-assembly-collapse-hmer-size", "", false, false),
        Spec::new("flow-assembly-collapse-partial-mode", "", true, false),
        Spec::new("flow-filter-lone-alleles", "", true, false),
        Spec::new("flow-filter-alleles-qual-threshold", "", false, false),
        Spec::new("flow-filter-alleles-sor-threshold", "", false, false),
    ]);
    fields.push(Spec::new("min-base-quality-score", "mbq", false, false));
    fields.push(Spec::new(
        "override-fragment-softclip-check",
        "",
        true,
        false,
    ));
    for spec in crate::flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection::arguments() {
        if !fields.iter().any(|x|x.name==spec.name){fields.push(spec);}
    }
    fields
}
fn bamKind(
    args: &ParsedArguments<'_>,
) -> HtsResult<crate::haplotype_bam_writer_native::WriterType> {
    use crate::haplotype_bam_writer_native::WriterType::*;
    Ok(match args.get("bam-writer-type").unwrap_or("CALLED_HAPLOTYPES"){
 "ALL_POSSIBLE_HAPLOTYPES"=>ALL_POSSIBLE_HAPLOTYPES,
 "CALLED_HAPLOTYPES"=>CALLED_HAPLOTYPES,
 "NO_HAPLOTYPES"=>NO_HAPLOTYPES,
 "CALLED_HAPLOTYPES_NO_READS"=>CALLED_HAPLOTYPES_NO_READS,
 v=>return Err(badEnum("bam-writer-type",v,"WriterType","ALL_POSSIBLE_HAPLOTYPES, CALLED_HAPLOTYPES, NO_HAPLOTYPES, CALLED_HAPLOTYPES_NO_READS")),
 })
}
fn parse<'a>(fields: &'a [Spec<'static>], raw: &[String]) -> HtsResult<ParsedArguments<'a>> {
    CommandLineArgumentParser::new(fields)
        .parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))
}
pub(super) fn badEnum(key: &str, value: &str, class: &str, choices: &str) -> Failure {
    Failure(1,format!("Argument {key} has a bad value: {value}. '{value}' is not a valid value for {class}. Allowed values are Possible values: {{{choices}}} "))
}
fn assemblyOptions(args: &ParsedArguments<'_>) -> HtsResult<(AssemblyArgs, CallerArgs)> {
    let mut config = AssemblyArgs::default();
    if enabled(args, MITOCHONDRIA_MODE_LONG_NAME, false) {
        config.assemblerArgs.recoverAllDanglingBranches = true;
        config.assemblerArgs.pruningLogOddsThreshold = DEFAULT_MITO_PRUNING_LOG_ODDS_THRESHOLD;
    } else if args.get("flow-mode") == Some("ADVANCED") {
        // Mitochondrial presets are applied first. Explicit options override both modes.
        config.assemblerArgs.pruningLogOddsThreshold = 3.0;
    }
    config.assemblerArgs.bindAssemblyOptions(args)?;
    config.graphOutput = args
        .get("graph-output")
        .filter(|v| *v != "null")
        .map(str::to_owned);
    config.useLinkedDeBruijnGraph = enabled(args, "linked-de-bruijn-graph", false);
    config.disableAdaptivePruning = enabled(args, "disable-adaptive-pruning", false);
    config.disableArtificialHaplotypeRecovery =
        enabled(args, "disable-artificial-haplotype-recovery", false);
    let mut caller = CallerArgs::default();
    caller.bindSmithWatermanArguments(args)?;
    let inFlow = matches!(args.get("flow-mode"), Some("ADVANCED" | "STANDARD"));
    caller.minBaseQualityScore=match args.get("min-base-quality-score") {
        Some(s)=>s.parse::<i8>().map_err(|_|Failure(1,format!("Argument min-base-quality-score has a bad value: {s}. Failure constructing 'Byte' from the string '{s}'.")))?,
        None if inFlow=>0,
        _=>caller.minBaseQualityScore,
    };
    caller.overrideSoftclipFragmentCheck =
        enabled(args, "override-fragment-softclip-check", inFlow);
    Ok((config, caller))
}
fn shardLimit(args: &ParsedArguments<'_>) -> HtsResult<i32> {
    use crate::sharding_vcf_writer_native::{maxVariantsPerShard, MAX_VARIANTS_PER_SHARD};
    maxVariantsPerShard(args.get(MAX_VARIANTS_PER_SHARD))
}
struct PairOptions<'a> {
    pcr: PCRErrorModel,
    implementation: &'a str,
    native: PairHMMNativeArgumentCollection,
    gap: i8,
    minIndel: i8,
    deletion: i8,
    insertion: i8,
    threshold: i8,
    mismappingRate: i32,
    disableCap: bool,
    likelihoods: ReadLikelihoodOptions,
}
fn pairOptions<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<PairOptions<'a>> {
    use crate::flow_based_argument_collection_native::doubleArg;
    let parsed = LikelihoodEngineArgumentCollection::parse(args)?;
    let implementation = args
        .get("pair-hmm-implementation")
        .unwrap_or("FASTEST_AVAILABLE");
    if implementation == "null" {
        return Err(crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException",
            "hmmType is null",
        ));
    }
    let pcr = parsed.pcrErrorModel.ok_or_else(|| {
        crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException",
            "pcrErrorModel is null",
        )
    })?;
    let rate = integer(args, "phred-scaled-global-read-mismapping-rate", 45)?;
    let advanced = args.get("flow-mode") == Some("ADVANCED");
    let likelihoods = ReadLikelihoodOptions {
        log10globalReadMismappingRate: if rate < 0 {
            f64::NEG_INFINITY
        } else {
            -f64::from(rate) / 10.0
        },
        symmetricallyNormalizeAllelesToReference: !enabled(
            args,
            "disable-symmetric-hmm-normalizing",
            false,
        ),
        dynamicDisqualification: enabled(
            args,
            "enable-dynamic-read-disqualification-for-genotyping",
            advanced,
        ),
        expectedErrorRatePerBase: doubleArg(
            args,
            "expected-mismatch-rate-for-read-disqualification",
            crate::read_likelihood_calculation_engine::DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
        )?,
        readDisqualificationScale: doubleArg(
            args,
            "dynamic-read-disqualification-threshold",
            if advanced {
                10.0
            } else {
                crate::pairhmm_likelihood_calculation_engine::DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR
            },
        )?,
    };
    Ok(PairOptions {
        pcr,
        implementation,
        likelihoods,
        mismappingRate: rate,
        gap: parsed.gcpHMM,
        minIndel: parsed.minUsableIndelScoreToUse,
        deletion: parsed.flatDeletionPenalty,
        insertion: parsed.flatInsertionPenalty,
        threshold: integer(args, "base-quality-score-threshold", 18)? as i8,
        disableCap: enabled(args, "disable-cap-base-qualities-to-map-quality", false),
        native: PairHMMNativeArgumentCollection {
            pairHmmNativeThreads: integer(args, "native-pair-hmm-threads", 4)?,
            useDoublePrecision: enabled(args, "native-pair-hmm-use-double-precision", false),
        },
    })
}
pub(crate) fn validate_args(raw: &[String]) -> HtsResult<bool> {
    let fields = arguments();
    let args = parse(&fields, raw)?;
    if enabled(&args, "help", false) || enabled(&args, "version", false) {
        return Ok(false);
    }
    shardLimit(&args)?;
    crate::smith_waterman::Implementation::from_cli(args.get("smith-waterman"))?;
    assemblyOptions(&args)?;
    pairOptions(&args)?;
    bamKind(&args)?;
    AssemblyRegionArgumentCollection::fromArguments(&args)?;
    M2ArgumentCollection::bindTraversalOptions(&args)?;
    crate::collect_f1r2_counts_argument_collection::CollectF1R2CountsArgumentCollection::new(
        &args,
    )?;
    Ok(true)
}
struct Output {
    engine: Mutect2Engine,
    writer: crate::haplotype_caller_engine_native::HaplotypeCallerWriter<
        Box<dyn VariantContextWriter>,
        crate::gvcf_block_combiner_native::TLODBlock,
    >,
    stats: PathBuf,
}
impl Output {
    fn begin(
        run: &Traversal<'_>,
        args: &ParsedArguments<'_>,
        fields: &[Spec<'_>],
    ) -> HtsResult<Self> {
        let pair = pairOptions(args)?;
        let sw = crate::smith_waterman::Implementation::from_cli(args.get("smith-waterman"))?
            .checked()?;
        use crate::mutect2_engine::flow::{FlowScorer, LikelihoodEngine};
        let inFlow = !matches!(run.mtac.flowMode, FlowMode::NONE);
        let implementation = args
            .get("likelihood-calculation-engine")
            .unwrap_or(if inFlow { "FlowBased" } else { "PairHMM" });
        let dragstr = || {
            if enabled(args, "dont-use-dragstr-pair-hmm-scores", false) {
                Ok(None)
            } else {
                crate::dragstr_param_utils_native::parse(
                    args.get("dragstr-params-path").filter(|v| *v != "null"),
                )
            }
        };
        let likelihood = match implementation {
            "PairHMM" => {
                let mut hmm = PairHMMLikelihoodCalculationEngine::new(
                    pair.gap,
                    pair.likelihoods,
                    pair.pcr,
                    pair.threshold,
                    pair.disableCap,
                    true,
                )?;
                if let Some(params) = dragstr()? {
                    hmm = hmm.withDragstrParams(params);
                }
                let mut hmm = crate::assembly_based_caller_utils_native::configurePairHMM(
                    hmm,
                    pair.implementation,
                    pair.native,
                    |v| crate::variant_walker_base_native::internal(v),
                )?;
                if let Some(path) =
                    crate::gatk_path::GATKPath::fromArguments(args, "pair-hmm-results-file")?
                {
                    hmm.startResults(path.getOutputStream()?)?;
                }
                LikelihoodEngine::Pair(Box::new(hmm))
            }
            "FlowBased" | "FlowBasedHMM" => {
                let mut fb=crate::flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection::parse(args)?;
                if inFlow && !args.has("flow-likelihood-parallel-threads") {
                    fb.flowLikelihoodParallelThreads = 2;
                }
                if inFlow && !args.has("flow-likelihood-optimized-comp") {
                    fb.flowLikelihoodOptimizedComp = true;
                }
                let scorer = if implementation == "FlowBasedHMM" {
                    fb.reuseReaderMatrix = false;
                    let hmm = crate::flow_based_hmm_engine_native::FlowBasedHMMEngine::new(
                        fb,
                        pair.gap,
                        pair.likelihoods.log10globalReadMismappingRate,
                        pair.pcr,
                        dragstr()?,
                        pair.minIndel,
                        pair.deletion,
                        pair.insertion,
                    )?;
                    FlowScorer::hmm(hmm, pair.likelihoods)
                } else {
                    FlowScorer::new(fb, pair.likelihoods)?
                };
                LikelihoodEngine::Flow(Box::new(scorer))
            }
            _ => {
                return Err(crate::queryname_sam::exception(
                    "java.lang.NullPointerException",
                    "Missing likelihood calculation engine",
                ))
            }
        };
        let mut engine = Mutect2Engine::withLikelihoodEngine(
            run,
            likelihood,
            pair.mismappingRate,
            assemblyOptions(args)?,
        )?;
        engine.setSmithWaterman(sw);
        let size = integer(
            args,
            "flow-assembly-collapse-hmer-size",
            if matches!(run.mtac.flowMode, FlowMode::NONE) {
                0
            } else {
                -1
            },
        )?;
        let threshold = if size == -1 {
            crate::flow_based_read_utils_native::determineFlowAssemblyCollapseHmer(run.header)?
        } else {
            size.max(0) as usize
        };
        if threshold > 0 {
            engine.collapse = Some((
                threshold,
                enabled(args, "flow-assembly-collapse-partial-mode", false),
            ));
        }
        let prefilterQuality = crate::flow_based_argument_collection_native::doubleArg(
            args,
            "flow-filter-alleles-qual-threshold",
            30.0,
        )? as f32;
        let prefilterSor = crate::flow_based_argument_collection_native::doubleArg(
            args,
            "flow-filter-alleles-sor-threshold",
            3.0,
        )? as f32;
        if enabled(
            args,
            "flow-filter-alleles",
            !matches!(run.mtac.flowMode, FlowMode::NONE),
        ) {
            engine.prefilter = Some(crate::allele_filtering::somatic::Options {
                quality: f64::from(prefilterQuality),
                sor: f64::from(prefilterSor),
                lone: enabled(args, "flow-filter-lone-alleles", false),
            });
        }
        use crate::m2_argument_collection::FlowMode;
        if let Some(name) = args.get("bam-output").filter(|v| *v != "null") {
            let path = HtsPath::new(name).map_err(crate::variant_walker::native::user)?;
            let output = path.toPath().map_err(crate::gatk_path::inputPathFailure)?;
            engine.bam = Some(crate::haplotype_bam_writer_native::HaplotypeBAMWriter::new(
                bamKind(args)?,
                output,
                enabled(args, "create-output-bam-index", true),
                enabled(args, "create-output-bam-md5", false),
                run.header,
            )?);
        }
        let dict = run.header.getSequenceDictionary();
        let mut metadata = Vec::new();
        let defaults = fields.iter().map(|f| (f.name, None)).collect::<Vec<_>>();
        getDefaultToolVCFHeaderLines(&mut metadata, args, "Mutect2", &defaults)?;
        let mut header = makeVCFHeader(
            dict,
            run.sampleNames,
            run.mtac,
            metadata,
            run.mtac.annotationDescriptions()?,
        )?;
        let output = args
            .get("output")
            .ok_or_else(|| Failure(1, "Missing output".into()))?;
        let path = HtsPath::new(output).map_err(crate::variant_walker::native::user)?;
        let mut stats = path
            .toPath()
            .map_err(crate::gatk_path::inputPathFailure)?
            .as_os_str()
            .to_owned();
        stats.push(".stats");
        // Mutect2 headers follow the reads, while GATKTool indexes use the
        // master dictionary if supplied, then the reference dictionary.
        let mut indexDictionary = Some(run.indexDictionary.clone());
        let limit = shardLimit(args)?;
        let sink = if limit > 0 {
            VariantWalkerBase::createVCFWriterWithShardLimit(
                args,
                &mut indexDictionary,
                output,
                limit,
            )?
        } else {
            VariantWalkerBase::createVCFWriterWithDictionary(args, &mut indexDictionary, output)?
        };
        let mut writer = crate::haplotype_caller_engine_native::HaplotypeCallerWriter::somatic(
            sink,
            run.mtac.emitReferenceConfidence,
            &run.mtac.GVCFGQBands,
        )?;
        if let Err(e) = writer.writeHeader(&mut header) {
            let _ = writer.close();
            return Err(e);
        }
        Ok(Self {
            engine,
            writer,
            stats: PathBuf::from(stats),
        })
    }
    fn apply(
        &mut self,
        run: &Traversal<'_>,
        ctx: &mut RegionContext<'_>,
        active: bool,
    ) -> HtsResult<()> {
        for record in self.engine.callRegion(run, ctx, active)? {
            self.writer.add(record)?;
        }
        Ok(())
    }
    fn success(&self, eval: &ActivityEvaluator<'_>) -> HtsResult<()> {
        eval.writeCallableSites(&self.stats)
    }
    fn close(mut self) -> HtsResult<()> {
        self.writer
            .close()
            .and(self.engine.closeResults())
            .and(self.engine.closeBam())
    }
}
fn run(raw: &[String]) -> HtsResult<()> {
    if raw
        .iter()
        .any(|s| matches!(s.as_str(), "--version" | "-version"))
    {
        crate::main_program::printVersionInfo();
        return Ok(());
    }
    let fields = arguments();
    let args = parse(&fields, raw)?;
    if enabled(&args, "help", false) {
        eprintln!("USAGE: Mutect2 -R reference.fasta -I tumor.bam [-I normal.bam -normal NAME] -O calls.vcf\nVersion:4.7.0.0\nCall somatic SNVs and indels via local assembly.\nUse --f1r2-tar-gz for orientation counts. For a single sample, -ERC selects NONE, BP_RESOLUTION or GVCF.");
        for required in [true, false] {
            eprintln!(
                "\n{} Arguments:",
                if required { "Required" } else { "Optional" }
            );
            for field in fields.iter().filter(|f| f.required == required) {
                eprint!("--{}", field.name);
                if !field.short.is_empty() && field.name != field.short {
                    eprint!(",-{}", field.short);
                }
                eprintln!(
                    " {}{}",
                    if field.flag { "<Boolean>" } else { "<value>" },
                    if field.collection {
                        " (repeatable)"
                    } else {
                        ""
                    }
                );
            }
        }
        return Ok(());
    }
    if enabled(&args, "version", false) {
        eprintln!("Version:4.7.0.0");
        println!("Tool returned:\n0");
        return Ok(());
    }
    shardLimit(&args)?;
    crate::smith_waterman::Implementation::from_cli(args.get("smith-waterman"))?;
    assemblyOptions(&args)?;
    pairOptions(&args)?;
    bamKind(&args)?;
    drive(
        &args,
        |input| Output::begin(input, &args, &fields),
        Output::apply,
        |out, eval| out.success(eval),
        Output::close,
    )?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}
pub(crate) fn run_cli_os(raw: &[OsString]) -> ExitCode {
    let args = raw
        .iter()
        .map(|s| s.to_str().map(str::to_owned))
        .collect::<Option<Vec<_>>>();
    crate::variant_walker::native::report(match args {
        Some(a) => run(&a),
        None => Err(Failure(
            1,
            "Mutect2 requires UTF-8 command arguments.".into(),
        )),
    })
}
