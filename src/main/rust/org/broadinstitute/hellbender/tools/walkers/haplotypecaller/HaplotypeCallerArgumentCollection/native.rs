//! JVM-free settings for HaplotypeCaller and HaplotypeCallerSpark. Options that
//! change a model must reach both its discovery and calling phases.
#![allow(non_snake_case)]
use crate::{
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    failure::{Failure, HtsResult},
    feature_input::FeatureInput,
    feature_manager_native::{getCodecForFile, Codec},
    haplotype_caller_engine_native::PloidyRegions,
    required_interval_argument_collection::checkIndex,
    variant_walker::native::user,
    genotype_assignment_method::GenotypeAssignmentMethod,
    haplotype_caller_engine_native::DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
    homo_sapiens_constants::{DEFAULT_PLOIDY, INDEL_HETEROZYGOSITY, SNP_HETEROZYGOSITY},
    output_mode::OutputMode,
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    smith_waterman::Implementation as SmithWatermanImplementation,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath}, samtools::SAMSequenceDictionary, tribble::AbstractFeatureReader,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};

// Register these separately: the standalone Spark caller accepts them,
// while ReadsPipelineSpark does not yet carry them through its handoff.
pub(crate) const CONTAMINATION_ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("contamination-fraction-to-filter", "contamination", false, false),
    Spec::new("contamination-fraction-per-sample-file", "contamination-file", false, false),
];

pub(crate) const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("sample-ploidy", "ploidy", false, false),
    Spec::new("ploidy-regions", "ploidy-regions", false, false).taggable(),
    Spec::new("output-mode", "", false, false),
    Spec::new("all-site-pls", "", true, false),
    Spec::new("genotype-assignment-method", "gam", false, false),
    Spec::new("use-posteriors-to-calculate-qual", "gp-qual", true, false),
    Spec::new("dont-use-dragstr-priors", "", true, false),
    Spec::new("use-new-qual-calculator", "new-qual", true, false),
    Spec::new("standard-min-confidence-threshold-for-calling", "stand-call-conf", false, false),
    Spec::new("base-quality-score-threshold", "", false, false),
    Spec::new("min-base-quality-score", "mbq", false, false),
    Spec::new("activeregion-alt-multiplier", "", false, false),
    Spec::new("mapping-quality-threshold-for-genotyping", "", false, false),
    Spec::new("max-effective-depth-adjustment-for-frd", "", false, false),
    Spec::new("use-flow-aligner-for-stepwise-hc-filtering", "", true, false),
    Spec::new("dont-use-soft-clipped-bases", "", true, false),
    Spec::new("soft-clip-low-quality-ends", "", true, false),
    Spec::new("do-not-correct-overlapping-quality", "", true, false),
    Spec::new("disable-optimizations", "", true, false),
    Spec::new("native-pair-hmm-threads", "", false, false),
    Spec::new("native-pair-hmm-use-double-precision", "", true, false),
    Spec::new("pair-hmm-implementation", "pairHMM", false, false),
    Spec::new("smith-waterman", "", false, false),
    Spec::new("max-mnp-distance", "mnp-dist", false, false),
    Spec::new("emit-ref-confidence", "ERC", false, false),
    Spec::new("sample-name", "ALIAS", false, false),
    Spec::new("keep-rg", "", false, false),
    Spec::new("override-fragment-softclip-check", "", true, false),
    Spec::new("do-not-run-physical-phasing", "", true, false),
    Spec::new("dont-genotype", "", true, false),
    Spec::new("just-determine-active-regions", "", true, false),
    Spec::new("reference-model-deletion-quality", "", false, false),
    Spec::new("indel-size-to-eliminate-in-ref-model", "", false, false),
    Spec::new("floor-blocks", "", true, false),
    Spec::new("gvcf-gq-bands", "GQB", false, true),
    Spec::new("dragstr-het-hom-ratio", "", false, false),
    Spec::new("dont-use-dragstr-pair-hmm-scores", "", true, false),
    Spec::new("pair-hmm-gap-continuation-penalty", "", false, false),
    Spec::new("disable-cap-base-qualities-to-map-quality", "", true, false),
    Spec::new("pcr-indel-model", "", false, false),
    Spec::new("phred-scaled-global-read-mismapping-rate", "", false, false),
    Spec::new("enable-dynamic-read-disqualification-for-genotyping", "", true, false),
    Spec::new("disable-symmetric-hmm-normalizing", "", true, false),
    Spec::new("dynamic-read-disqualification-threshold", "", false, false),
    Spec::new("expected-mismatch-rate-for-read-disqualification", "", false, false),
    Spec::new("disable-spanning-event-genotyping", "", true, false),
    Spec::new("use-filtered-reads-for-annotations", "", true, false),
    Spec::new("allele-informative-reads-overlap-margin", "", false, false),
    Spec::new("max-genotype-count", "", false, false),
    Spec::new("max-alternate-alleles", "", false, false),
    Spec::new("annotate-with-num-discovered-alleles", "", true, false),
    Spec::new("heterozygosity", "", false, false),
    Spec::new("indel-heterozygosity", "", false, false),
    Spec::new("heterozygosity-stdev", "", false, false),
    Spec::new("adaptive-pruning", "", true, false),
    Spec::new("do-not-recover-dangling-branches", "", true, false),
    Spec::new("recover-dangling-heads", "", true, false),
    Spec::new("kmer-size", "", false, true),
    Spec::new("dont-increase-kmer-sizes-for-cycles", "", true, false),
    Spec::new("allow-non-unique-kmers-in-ref", "", true, false),
    Spec::new("num-pruning-samples", "", false, false),
    Spec::new("min-dangling-branch-length", "", false, false),
    Spec::new("recover-all-dangling-branches", "", true, false),
    Spec::new("max-num-haplotypes-in-population", "", false, false),
    Spec::new("min-pruning", "", false, false),
    Spec::new("adaptive-pruning-initial-error-rate", "", false, false),
    Spec::new("pruning-lod-threshold", "", false, false),
    Spec::new("pruning-seeding-lod-threshold", "", false, false),
    Spec::new("max-unpruned-variants", "", false, false),
    Spec::new("linked-de-bruijn-graph", "", true, false),
    Spec::new("disable-artificial-haplotype-recovery", "", true, false),
    Spec::new("enable-legacy-graph-cycle-detection", "", true, false),
    Spec::new("num-matching-bases-in-dangling-end-to-recover", "", false, false),
    Spec::new("error-correction-log-odds", "", false, false),
    Spec::new("error-correct-reads", "", true, false),
    Spec::new("kmer-length-for-read-error-correction", "", false, false),
    Spec::new("min-observations-for-kmer-to-be-solid", "", false, false),
    Spec::new("dbsnp", "D", false, false),
    Spec::new("comparison", "comp", false, true),
    Spec::new("bam-output", "bamout", false, false),
];

// AssemblyBasedCallerArgumentCollection keeps the scores for all three
// alignments independent, including their different default penalties.
pub(crate) const SMITH_WATERMAN_ARGUMENTS: [[&str; 4]; 3] = [
    [
        "smith-waterman-dangling-end-match-value",
        "smith-waterman-dangling-end-mismatch-penalty",
        "smith-waterman-dangling-end-gap-open-penalty",
        "smith-waterman-dangling-end-gap-extend-penalty",
    ],
    [
        "smith-waterman-haplotype-to-reference-match-value",
        "smith-waterman-haplotype-to-reference-mismatch-penalty",
        "smith-waterman-haplotype-to-reference-gap-open-penalty",
        "smith-waterman-haplotype-to-reference-gap-extend-penalty",
    ],
    [
        "smith-waterman-read-to-haplotype-match-value",
        "smith-waterman-read-to-haplotype-mismatch-penalty",
        "smith-waterman-read-to-haplotype-gap-open-penalty",
        "smith-waterman-read-to-haplotype-gap-extend-penalty",
    ],
];

#[derive(Clone, Copy)]
pub(crate) enum PairHMM {
    Exact,
    Original,
    Logless,
    FastestAvailable,
    Vector { openMP: bool },
}

// Arguments outlive the command line in ReadsPipelineSpark.prepare.
// Keep the resolved path and the tag that appears in index errors.
struct PloidyInput {
    path: HtsPath,
    tag: Option<String>,
}

pub(crate) struct HaplotypeCallerArgumentCollection {
    ploidyRegions: Option<Box<PloidyInput>>,
    pub assemblyArgs: AssemblyBasedCallerArgumentCollection,
    pub smithWatermanImplementation: SmithWatermanImplementation,
    pub samplePloidy: i32,
    pub outputMode: OutputMode,
    pub annotateAllSitesWithPLs: bool,
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
    pub usePosteriorProbabilitiesToCalculateQual: bool,
    pub standardConfidenceForCalling: f64,
    pub baseQualityScoreThreshold: i8,
    pub activeRegionAltMultiplier: f64,
    pub mappingQualityThreshold: i32,
    pub doNotCorrectOverlappingBaseQualities: bool,
    pub disableOptimizations: bool,
    pub pairHMMNativeArgs: PairHMMNativeArgumentCollection,
    pub pairHMM: PairHMM,
    pub sampleNameToUse: Option<String>,
    pub keepRG: Option<String>,
    pub doNotRunPhysicalPhasing: bool,
    pub dontGenotype: bool,
    pub justDetermineActiveRegions: bool,
    pub refModelDelQual: i8,
    pub indelSizeToEliminateInRefModel: i32,
    pub floorBlocks: bool,
    pub GVCFGQBands: Option<Vec<i32>>,
    pub gcpHMM: i32,
    pub disableCapReadQualitiesToMapQ: bool,
    pub pcrErrorModel: PCRErrorModel,
    pub phredScaledGlobalReadMismappingRate: i32,
    pub dynamicDisqualification: bool,
    pub disableSymmetricNormalization: bool,
    pub readDisqualificationScale: f64,
    pub expectedErrorRatePerBase: f64,
    pub disableSpanningEventGenotyping: bool,
    pub useFilteredReadMapForAnnotations: bool,
    pub informativeReadOverlapMargin: i32,
    pub maxGenotypeCount: i32,
    pub maxAlternateAlleles: i32,
    pub annotateDiscovered: bool,
    pub snpHeterozygosity: f64,
    pub indelHeterozygosity: f64,
    pub heterozygosityStandardDeviation: f64,
    pub maxMnpDistance: i32,
}

impl Default for HaplotypeCallerArgumentCollection {
    fn default() -> Self {
        Self {
            ploidyRegions: None,
            assemblyArgs: AssemblyBasedCallerArgumentCollection::default(),
            smithWatermanImplementation: SmithWatermanImplementation::FASTEST_AVAILABLE,
            samplePloidy: DEFAULT_PLOIDY,
            outputMode: OutputMode::EMIT_VARIANTS_ONLY,
            annotateAllSitesWithPLs: false,
            genotypeAssignmentMethod: GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
            usePosteriorProbabilitiesToCalculateQual: false,
            standardConfidenceForCalling: 30.0,
            baseQualityScoreThreshold: 18,
            activeRegionAltMultiplier: 1.0,
            mappingQualityThreshold: DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
            doNotCorrectOverlappingBaseQualities: false,
            disableOptimizations: false,
            pairHMMNativeArgs: PairHMMNativeArgumentCollection::default(),
            pairHMM: PairHMM::FastestAvailable,
            sampleNameToUse: None,
            keepRG: None,
            doNotRunPhysicalPhasing: false,
            dontGenotype: false,
            justDetermineActiveRegions: false,
            refModelDelQual: 30,
            indelSizeToEliminateInRefModel: 10,
            floorBlocks: false,
            GVCFGQBands: None,
            gcpHMM: 10,
            disableCapReadQualitiesToMapQ: false,
            pcrErrorModel: PCRErrorModel::CONSERVATIVE,
            phredScaledGlobalReadMismappingRate: 45,
            dynamicDisqualification: false,
            disableSymmetricNormalization: false,
            readDisqualificationScale: crate::pairhmm_likelihood_calculation_engine::DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR,
            expectedErrorRatePerBase: crate::read_likelihood_calculation_engine::DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            disableSpanningEventGenotyping: false,
            useFilteredReadMapForAnnotations: false,
            informativeReadOverlapMargin: 2,
            maxGenotypeCount: 1024,
            maxAlternateAlleles: 6,
            annotateDiscovered: false,
            snpHeterozygosity: SNP_HETEROZYGOSITY,
            indelHeterozygosity: INDEL_HETEROZYGOSITY,
            heterozygosityStandardDeviation: 0.01,
            maxMnpDistance: 0,
        }
    }
}

fn bad(key: &str, value: &str, class: &str) -> Failure {
    Failure(1, format!(
        "Argument {key} has a bad value: {value}. Failure constructing '{class}' from the string '{value}'."
    ))
}

fn nullPrimitive(key: &str) -> Failure {
    // Barclay identifies the field by its short and long names here.
    let alias = ARGUMENTS.iter().chain(CONTAMINATION_ARGUMENTS)
        .find(|spec| spec.name == key && !spec.short.is_empty())
        .map_or_else(|| key.to_owned(), |spec| format!("{}/{key}", spec.short));
    Failure(1, format!(
        "Illegal argument value: Argument '{alias}' is not a nullable argument type."
    ))
}

fn integerValue(key: &str, raw: &str) -> HtsResult<i32> {
    if raw == "null" { return Err(nullPrimitive(key)); }
    parseInt(&JStr::from(raw)).map_err(|_| bad(key, raw, "Integer"))
}

pub(crate) fn integer(args: &ParsedArguments, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map_or(Ok(default), |v| integerValue(key, v))
}

fn integers(args: &ParsedArguments, key: &str, dest: &mut Vec<i32>) -> HtsResult<()> {
    // Barclay expands argument files and clears collection defaults before
    // binding. Preserve duplicates and reuse a default list's allocation.
    let supplied = args.values(key);
    dest.clear();
    dest.reserve(supplied.len());
    for value in supplied {
        dest.push(parseInt(&JStr::from(value.as_str())).map_err(|_| bad(key, value, "Integer"))?);
    }
    Ok(())
}

fn byte(key: &str, raw: &str) -> HtsResult<i8> {
    if raw == "null" { return Err(nullPrimitive(key)); }
    parseInt(&JStr::from(raw)).ok().and_then(|v| i8::try_from(v).ok())
        .ok_or_else(|| bad(key, raw, "Byte"))
}

fn doubleValue(key: &str, raw: &str) -> HtsResult<f64> {
    if raw == "null" { return Err(nullPrimitive(key)); }
    double::parseDouble(&JStr::from(raw)).map_err(|_| bad(key, raw, "Double"))
}

pub(crate) fn decimal(args: &ParsedArguments, key: &str, default: f64) -> HtsResult<f64> {
    args.get(key).map_or(Ok(default), |v| doubleValue(key, v))
}

fn alignmentScore(
    key: &str, raw: &str, caller: &mut AssemblyBasedCallerArgumentCollection,
) -> HtsResult<()> {
    // Consult only an explicitly supplied score. Each group has its own
    // defaults. In particular, the two haplotype alignments are asymmetric.
    for (keys, parameters) in SMITH_WATERMAN_ARGUMENTS.iter().zip([
        &mut caller.danglingEndSWParameters,
        &mut caller.haplotypeToReferenceSWParameters,
        &mut caller.readToHaplotypeSWParameters,
    ]) {
        let Some(i) = keys.iter().position(|&name| name == key) else { continue };
        let value = integerValue(key, raw)?;
        if (i == 0 && value < 0) || (i != 0 && value > 0) {
            let bound = if i == 0 { "minimum" } else { "maximum" };
            return Err(Failure(1, format!(
                "Argument {key} has a bad value: {value}. {bound} allowed value 0"
            )));
        }
        match i {
            0 => parameters.match_value = value,
            1 => parameters.mismatch_penalty = value,
            2 => parameters.gap_open_penalty = value,
            _ => parameters.gap_extend_penalty = value,
        }
        return Ok(());
    }
    Err(Failure(69, format!("Unsupported alignment score --{key}")))
}

fn enumError(key: &str, raw: &str, class: &str, allowed: &str) -> Failure {
    Failure(1, format!(
        "Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for {class}. Allowed values are Possible values: {{{allowed}}} "
    ))
}

impl HaplotypeCallerArgumentCollection {
    /// GATKSparkTool opens feature inputs before running the pipeline.
    /// Index failures must precede BQSR and the optional output BAM. Do not
    /// parse the count column until the HC engine has its reads dictionary.
    pub(crate) fn validatePloidyInput(&self) -> HtsResult<()> {
        self.indexedPloidyInput().map(|_| ())
    }

    /// FeatureDataSource retains the index status at open. A local caller
    /// needs it again after interval parsing, when GATKTool validates the
    /// feature dictionaries. Do not reopen an unindexed BED for this check.
    pub(crate) fn indexedPloidyInput(&self) -> HtsResult<Option<&HtsPath>> {
        let Some(input) = &self.ploidyRegions else { return Ok(None); };
        let spec = &input.path;
        let path = spec.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: It doesn't exist.",
                spec.getURIString()
            )));
        }
        let Codec::Bed(codec) = getCodecForFile(spec.getURIString())? else {
            return Err(Failure(69, "Ploidy regions currently require a local BED file.".into()));
        };
        let raw = spec.getRawInputString();
        let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(raw, codec, false)
            .map_err(user)?;
        let checked = reader.hasIndex().map_err(user).and_then(|indexed| {
            checkIndex(raw, input.tag.as_deref(), indexed)?;
            Ok(indexed.then_some(spec))
        });
        let closed = reader.close();
        let path = checked?;
        closed.map_err(user)?;
        Ok(path)
    }

    pub(crate) fn loadPloidyRegions(&self, dictionary: &SAMSequenceDictionary) -> HtsResult<PloidyRegions> {
        let Some(input) = &self.ploidyRegions else { return Ok(PloidyRegions::default()); };
        PloidyRegions::fromBed(input.path.getRawInputString(), input.tag.as_deref(), dictionary)
    }

    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let mut x = Self::default();
        let mut unsupported = None;
        // Parse a supplied field once, in Barclay option order. This keeps
        // the first conversion failure and avoids visiting every default
        // (including all twelve alignment penalties) on every invocation.
        for key in args.names() {
            let raw = match key {
                "gvcf-gq-bands" => {
                    let mut bands = Vec::new();
                    integers(args, key, &mut bands)?;
                    x.GVCFGQBands = Some(bands);
                    continue;
                }
                "kmer-size" => {
                    integers(args, key, &mut x.assemblyArgs.assemblerArgs.assemblerArgs.kmerSizes)?;
                    continue;
                }
                _ => match args.get(key) {
                    Some(raw) => raw,
                    None => continue,
                },
            };
            let enabled = raw == "true";
            let assembly = &mut x.assemblyArgs.assemblerArgs;
            let graph = &mut assembly.assemblerArgs;
            match key {
                "ploidy-regions" => {
                    let tag = args.tags(key).first().and_then(Option::as_deref);
                    if raw == "null" && tag.is_none() { continue; }
                    let input = FeatureInput::from_argument(raw, tag)?;
                    if !input.asHtsPath().getScheme().eq_ignore_ascii_case("file") {
                        return Err(Failure(69, "Ploidy regions currently require a local BED file.".into()));
                    }
                    x.ploidyRegions = Some(Box::new(PloidyInput {
                        path: input.asHtsPath().clone(),
                        tag: input.getTag().map(str::to_owned),
                    }));
                }
                "sample-name" => x.sampleNameToUse = (raw != "null").then(|| raw.to_owned()),
                "keep-rg" => x.keepRG = (raw != "null").then(|| raw.to_owned()),
                // An explicit null for a boxed Double or enum must not
                // silently become an ordinary default. These Java paths
                // require a nullable model setting at initialization.
                "heterozygosity" | "smith-waterman" | "output-mode" | "genotype-assignment-method"
                | "pair-hmm-implementation" | "pcr-indel-model" if raw == "null" => {
                    unsupported.get_or_insert(key);
                }
                "smith-waterman" => x.smithWatermanImplementation = match raw {
                    "FASTEST_AVAILABLE" => SmithWatermanImplementation::FASTEST_AVAILABLE,
                    "AVX_ENABLED" => SmithWatermanImplementation::AVX_ENABLED,
                    "JAVA" => SmithWatermanImplementation::JAVA,
                    _ => return Err(enumError(
                        key, raw, "Implementation", "FASTEST_AVAILABLE, AVX_ENABLED, JAVA",
                    )),
                },
                "output-mode" => x.outputMode = match raw {
                    "EMIT_VARIANTS_ONLY" => OutputMode::EMIT_VARIANTS_ONLY,
                    "EMIT_ALL_CONFIDENT_SITES" => OutputMode::EMIT_ALL_CONFIDENT_SITES,
                    "EMIT_ALL_ACTIVE_SITES" => OutputMode::EMIT_ALL_ACTIVE_SITES,
                    _ => return Err(enumError(
                        key, raw, "OutputMode",
                        "EMIT_VARIANTS_ONLY, EMIT_ALL_CONFIDENT_SITES, EMIT_ALL_ACTIVE_SITES",
                    )),
                },
                "genotype-assignment-method" => {
                    x.genotypeAssignmentMethod = GenotypeAssignmentMethod::valueOf(raw).ok_or_else(|| {
                        let values = GenotypeAssignmentMethod::VALUES.map(|(_, name)| name);
                        enumError(key, raw, "GenotypeAssignmentMethod", &values.join(", "))
                    })?;
                }
                "pair-hmm-implementation" => x.pairHMM = match raw {
                    "EXACT" => PairHMM::Exact,
                    "ORIGINAL" => PairHMM::Original,
                    "LOGLESS_CACHING" => PairHMM::Logless,
                    "AVX_LOGLESS_CACHING" => PairHMM::Vector { openMP: false },
                    "AVX_LOGLESS_CACHING_OMP" => PairHMM::Vector { openMP: true },
                    "FASTEST_AVAILABLE" => PairHMM::FastestAvailable,
                    _ => return Err(enumError(
                        key, raw, "Implementation",
                        "EXACT, ORIGINAL, LOGLESS_CACHING, AVX_LOGLESS_CACHING, AVX_LOGLESS_CACHING_OMP, FASTEST_AVAILABLE",
                    )),
                },
                "pcr-indel-model" => x.pcrErrorModel = match raw {
                    "NONE" => PCRErrorModel::NONE,
                    "HOSTILE" => PCRErrorModel::HOSTILE,
                    "AGGRESSIVE" => PCRErrorModel::AGGRESSIVE,
                    "CONSERVATIVE" => PCRErrorModel::CONSERVATIVE,
                    _ => return Err(enumError(
                        key, raw, "PCRErrorModel", "NONE, HOSTILE, AGGRESSIVE, CONSERVATIVE",
                    )),
                },
                "adaptive-pruning" => assembly.useAdaptivePruning = enabled,
                "do-not-recover-dangling-branches" => assembly.doNotRecoverDanglingBranches = enabled,
                "dont-increase-kmer-sizes-for-cycles" => graph.dontIncreaseKmerSizesForCycles = enabled,
                "allow-non-unique-kmers-in-ref" => graph.allowNonUniqueKmersInRef = enabled,
                "num-pruning-samples" => graph.numPruningSamples = integerValue(key, raw)?,
                "min-dangling-branch-length" => graph.minDanglingBranchLength = integerValue(key, raw)?,
                "recover-all-dangling-branches" => graph.recoverAllDanglingBranches = enabled,
                "max-num-haplotypes-in-population" => {
                    graph.maxNumHaplotypesInPopulation = integerValue(key, raw)?;
                }
                "min-pruning" => graph.minPruneFactor = integerValue(key, raw)?,
                "adaptive-pruning-initial-error-rate" => {
                    graph.initialErrorRateForPruning = doubleValue(key, raw)?;
                }
                "pruning-lod-threshold" => graph.pruningLogOddsThreshold = doubleValue(key, raw)?,
                "pruning-seeding-lod-threshold" => {
                    graph.pruningSeedingLogOddsThreshold = doubleValue(key, raw)?;
                }
                "max-unpruned-variants" => graph.maxUnprunedVariants = integerValue(key, raw)?,
                "enable-legacy-graph-cycle-detection" => graph.enableLegacyGraphCycleDetection = enabled,
                "num-matching-bases-in-dangling-end-to-recover" => {
                    graph.minMatchingBasesToDanglingEndRecovery = integerValue(key, raw)?;
                }
                "sample-ploidy" => x.samplePloidy = integerValue(key, raw)?,
                "all-site-pls" => x.annotateAllSitesWithPLs = enabled,
                "use-posteriors-to-calculate-qual" => x.usePosteriorProbabilitiesToCalculateQual = enabled,
                "standard-min-confidence-threshold-for-calling" => {
                    x.standardConfidenceForCalling = doubleValue(key, raw)?;
                }
                "base-quality-score-threshold" => x.baseQualityScoreThreshold = byte(key, raw)?,
                "min-base-quality-score" => x.assemblyArgs.minBaseQualityScore = byte(key, raw)?,
                "activeregion-alt-multiplier" => x.activeRegionAltMultiplier = doubleValue(key, raw)?,
                "mapping-quality-threshold-for-genotyping" => {
                    x.mappingQualityThreshold = integerValue(key, raw)?;
                }
                "override-fragment-softclip-check" => x.assemblyArgs.overrideSoftclipFragmentCheck = enabled,
                "do-not-run-physical-phasing" => x.doNotRunPhysicalPhasing = enabled,
                "dont-genotype" => x.dontGenotype = enabled,
                "just-determine-active-regions" => x.justDetermineActiveRegions = enabled,
                "reference-model-deletion-quality" => x.refModelDelQual = byte(key, raw)?,
                "indel-size-to-eliminate-in-ref-model" => {
                    x.indelSizeToEliminateInRefModel = integerValue(key, raw)?;
                }
                "floor-blocks" => x.floorBlocks = enabled,
                "pair-hmm-gap-continuation-penalty" => x.gcpHMM = integerValue(key, raw)?,
                "disable-cap-base-qualities-to-map-quality" => x.disableCapReadQualitiesToMapQ = enabled,
                "phred-scaled-global-read-mismapping-rate" => {
                    x.phredScaledGlobalReadMismappingRate = integerValue(key, raw)?;
                }
                "enable-dynamic-read-disqualification-for-genotyping" => x.dynamicDisqualification = enabled,
                "disable-symmetric-hmm-normalizing" => x.disableSymmetricNormalization = enabled,
                "dynamic-read-disqualification-threshold" => {
                    x.readDisqualificationScale = doubleValue(key, raw)?;
                }
                "expected-mismatch-rate-for-read-disqualification" => {
                    x.expectedErrorRatePerBase = doubleValue(key, raw)?;
                }
                "disable-spanning-event-genotyping" => x.disableSpanningEventGenotyping = enabled,
                "use-filtered-reads-for-annotations" => x.useFilteredReadMapForAnnotations = enabled,
                "allele-informative-reads-overlap-margin" => {
                    x.informativeReadOverlapMargin = integerValue(key, raw)?;
                }
                "max-genotype-count" => x.maxGenotypeCount = integerValue(key, raw)?,
                "max-alternate-alleles" => x.maxAlternateAlleles = integerValue(key, raw)?,
                "annotate-with-num-discovered-alleles" => x.annotateDiscovered = enabled,
                "heterozygosity" => x.snpHeterozygosity = doubleValue(key, raw)?,
                "indel-heterozygosity" => x.indelHeterozygosity = doubleValue(key, raw)?,
                "heterozygosity-stdev" => x.heterozygosityStandardDeviation = doubleValue(key, raw)?,
                "max-mnp-distance" => x.maxMnpDistance = integerValue(key, raw)?,
                "dont-use-soft-clipped-bases" => x.assemblyArgs.dontUseSoftClippedBases = enabled,
                "soft-clip-low-quality-ends" => x.assemblyArgs.softClipLowQualityEnds = enabled,
                "do-not-correct-overlapping-quality" => x.doNotCorrectOverlappingBaseQualities = enabled,
                "disable-optimizations" => x.disableOptimizations = enabled,
                "native-pair-hmm-threads" => x.pairHMMNativeArgs.pairHmmNativeThreads = integerValue(key, raw)?,
                "native-pair-hmm-use-double-precision" => x.pairHMMNativeArgs.useDoublePrecision = enabled,
                "error-correction-log-odds" => {
                    graph.pileupErrorCorrectionLogOdds = doubleValue(key, raw)?;
                    if graph.pileupErrorCorrectionLogOdds != f64::NEG_INFINITY {
                        unsupported.get_or_insert(key);
                    }
                }
                "kmer-length-for-read-error-correction" => {
                    graph.kmerLengthForReadErrorCorrection = integerValue(key, raw)?;
                }
                "min-observations-for-kmer-to-be-solid" => {
                    graph.minObservationsForKmerToBeSolid = integerValue(key, raw)?;
                }
                // The Java caller uses these settings only with a DRAGstr
                // resource or an active FRD model. Validate their types even
                // when the associated optional model is disabled.
                "dragstr-het-hom-ratio" | "max-effective-depth-adjustment-for-frd" => {
                    integerValue(key, raw)?;
                }
                "dont-use-dragstr-priors" | "dont-use-dragstr-pair-hmm-scores"
                | "disable-artificial-haplotype-recovery" => {}
                // Deprecated switches have no consumers in this version.
                "recover-dangling-heads" | "use-new-qual-calculator" => {}
                "error-correct-reads" | "linked-de-bruijn-graph"
                | "use-flow-aligner-for-stepwise-hc-filtering" if enabled => {
                    unsupported.get_or_insert(key);
                }
                _ if key.starts_with("smith-waterman-") => {
                    alignmentScore(key, raw, &mut x.assemblyArgs)?;
                }
                _ => {}
            }
        }
        if let Some(key) = unsupported {
            return Err(Failure(69, format!("Native HaplotypeCaller cannot yet honor --{key}")));
        }
        Ok(x)
    }
}
