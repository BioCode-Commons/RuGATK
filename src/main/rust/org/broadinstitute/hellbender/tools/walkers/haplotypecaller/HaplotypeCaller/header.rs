//! HaplotypeCaller command-line metadata only. The CLI binds and validates arguments separately.
#[cfg(feature = "htsjdk-jni")]
use crate::{
    command_line_program::{self as program, Argument, Cardinality},
    default_gatk_variant_annotation_argument_collection as annotations,
    gatk_annotation_plugin_descriptor as plugins,
    reference_types::HtsResult,
    variant_walker::arguments::arg,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

// HaplotypeCallerArgumentCollection builds this list once. Keep the
// writer bounds and their pre-parse command-line form in the same order.
macro_rules! default_gq_bands {
    ($($bound:literal),+ $(,)?) => {
        pub(super) const DEFAULT_GQ_BANDS: &[i32] = &[$($bound),+];
        pub(super) const DEFAULT_GQ_LABELS: &[&str] = &[$(stringify!($bound)),+];
    };
}
default_gq_bands! {
     1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15,
    16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
    31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45,
    46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60,
    70, 80, 90, 99,
}

// Declaration order and scalar defaults exposed by Barclay NamedArgumentDefinition
// on GATK 4.7.0.0 HaplotypeCaller, before HC adjusts settings for the selected mode.
// Collections with nonempty defaults are expanded below only if omitted.
pub(super) const DECLARATIONS: &[(&str, &str)] = &[
    // GenotypeCalculationArgumentCollection
    ("use-posteriors-to-calculate-qual", "false"),
    ("dont-use-dragstr-priors", "false"),
    ("use-new-qual-calculator", "true"),
    ("annotate-with-num-discovered-alleles", "false"),
    ("heterozygosity", "0.001"),
    ("indel-heterozygosity", "1.25E-4"),
    ("heterozygosity-stdev", "0.01"),
    ("standard-min-confidence-threshold-for-calling", "30.0"),
    ("max-alternate-alleles", "6"),
    ("max-genotype-count", "1024"),
    ("sample-ploidy", "2"),
    ("population-callset", "null"),
    ("num-reference-samples-if-no-call", "0"),
    ("genotype-assignment-method", "USE_PLS_TO_ASSIGN"),
    // StandardCallerArgumentCollection
    ("contamination-fraction-to-filter", "0.0"),
    ("contamination-fraction-per-sample-file", "null"),
    ("output-mode", "EMIT_VARIANTS_ONLY"),
    ("all-site-pls", "false"),
    // FlowBasedAlignmentArgumentCollection
    ("flow-likelihood-parallel-threads", "0"),
    ("flow-likelihood-optimized-comp", "false"),
    ("trim-to-haplotype", "true"),
    ("exact-matching", "false"),
    // FlowBasedArgumentCollection
    ("flow-use-t0-tag", "false"),
    ("flow-remove-non-single-base-pair-indels", "false"),
    ("flow-remove-one-zero-probs", "false"),
    ("flow-quantization-bins", "121"),
    ("flow-fill-empty-bins-value", "0.001"),
    ("flow-symmetric-indel-probs", "false"),
    ("flow-report-insertion-or-deletion", "false"),
    ("flow-disallow-probs-larger-than-call", "false"),
    ("flow-lump-probs", "false"),
    ("flow-retain-max-n-probs-base-format", "false"),
    ("flow-probability-scaling-factor", "10"),
    ("flow-order-cycle-length", "4"),
    ("flow-matrix-mods", "null"),
    ("keep-boundary-flows", "false"),
    // HaplotypeCallerArgumentCollection
    ("ploidy-regions", "null"),
    ("sample-name", "null"),
    // DbsnpArgumentCollection
    ("dbsnp", "null"),
    // HaplotypeCallerArgumentCollection
    ("comparison", "null"),
    ("activeregion-alt-multiplier", "1.0"),
    ("gvcf-gq-bands", "null"),
    ("floor-blocks", "false"),
    ("indel-size-to-eliminate-in-ref-model", "10"),
    ("disable-optimizations", "false"),
    ("dragen-mode", "false"),
    ("dragen-378-concordance-mode", "false"),
    ("flow-mode", "NONE"),
    ("apply-bqd", "false"),
    ("apply-frd", "false"),
    ("disable-spanning-event-genotyping", "false"),
    ("transform-dragen-mapping-quality", "false"),
    ("mapping-quality-threshold-for-genotyping", "20"),
    ("max-effective-depth-adjustment-for-frd", "0"),
    ("keep-rg", "null"),
    ("just-determine-active-regions", "false"),
    ("debug-assembly-region-state", "null"),
    ("debug-genotyper-output", "null"),
    ("dont-genotype", "false"),
    ("do-not-run-physical-phasing", "false"),
    ("do-not-correct-overlapping-quality", "false"),
    ("use-filtered-reads-for-annotations", "false"),
    ("use-flow-aligner-for-stepwise-hc-filtering", "false"),
    // HaplotypeCallerReadThreadingAssemblerArgumentCollection
    ("adaptive-pruning", "false"),
    ("do-not-recover-dangling-branches", "false"),
    ("recover-dangling-heads", "false"),
    // ReadThreadingAssemblerArgumentCollection
    ("kmer-size", "null"),
    ("dont-increase-kmer-sizes-for-cycles", "false"),
    ("allow-non-unique-kmers-in-ref", "false"),
    ("num-pruning-samples", "1"),
    ("min-dangling-branch-length", "4"),
    ("recover-all-dangling-branches", "false"),
    ("max-num-haplotypes-in-population", "128"),
    ("min-pruning", "2"),
    ("adaptive-pruning-initial-error-rate", "0.001"),
    ("pruning-lod-threshold", "2.302585092994046"),
    ("pruning-seeding-lod-threshold", "9.210340371976184"),
    ("max-unpruned-variants", "100"),
    ("linked-de-bruijn-graph", "false"),
    ("disable-artificial-haplotype-recovery", "false"),
    ("enable-legacy-graph-cycle-detection", "false"),
    ("debug-assembly", "false"),
    ("debug-graph-transformations", "false"),
    ("debug-assembly-variants-out", "null"),
    ("graph-output", "null"),
    ("haplotype-debug-histogram-output", "null"),
    ("capture-assembly-failure-bam", "false"),
    ("num-matching-bases-in-dangling-end-to-recover", "-1"),
    ("error-correction-log-odds", "-Infinity"),
    ("error-correct-reads", "false"),
    ("kmer-length-for-read-error-correction", "25"),
    ("min-observations-for-kmer-to-be-solid", "20"),
    // LikelihoodEngineArgumentCollection
    ("likelihood-calculation-engine", "PairHMM"),
    ("base-quality-score-threshold", "18"),
    ("dragstr-params-path", "null"),
    ("dragstr-het-hom-ratio", "2"),
    ("dont-use-dragstr-pair-hmm-scores", "false"),
    ("pair-hmm-gap-continuation-penalty", "10"),
    ("expected-mismatch-rate-for-read-disqualification", "0.02"),
    ("pair-hmm-implementation", "FASTEST_AVAILABLE"),
    ("dragen-pd-pair-hmm-implementation", "FASTEST_AVAILABLE"),
    ("pcr-indel-model", "CONSERVATIVE"),
    ("phred-scaled-global-read-mismapping-rate", "45"),
    ("disable-symmetric-hmm-normalizing", "false"),
    ("disable-cap-base-qualities-to-map-quality", "false"),
    (
        "enable-dynamic-read-disqualification-for-genotyping",
        "false",
    ),
    ("dynamic-read-disqualification-threshold", "1.0"),
    ("pair-hmm-results-file", "null"),
    // PairHMMNativeArgumentCollection
    ("native-pair-hmm-threads", "4"),
    ("native-pair-hmm-use-double-precision", "false"),
    // PDPairHMMNativeArgumentCollection
    ("native-dragen-pd-pair-hmm-threads", "8"),
    ("native-dragen-pd-pair-avx-level", "FASTEST_AVAILABLE"),
    ("native-dragen-pd-pair-memory-limit", "1024"),
    (
        "native-dragen-pd-pair-open-mp-settings",
        "FASTEST_AVAILABLE",
    ),
    // LikelihoodEngineArgumentCollection
    ("flow-hmm-engine-min-indel-adjust", "6"),
    ("flow-hmm-engine-flat-insertion-penatly", "45"),
    ("flow-hmm-engine-flat-deletion-penatly", "45"),
    // PileupDetectionArgumentCollection
    ("pileup-detection", "false"),
    ("use-pdhmm", "false"),
    ("use-pdhmm-overlap-optimization", "false"),
    ("pdhmm-results-file", "null"),
    ("make-determined-haps-from-pd-code", "false"),
    ("print-pileupcalling-status", "false"),
    ("fallback-gga-if-pdhmm-fails", "true"),
    ("pileup-detection-enable-indel-pileup-calling", "false"),
    ("pileup-detection-active-region-phred-threshold", "0.0"),
    ("num-artificial-haplotypes-to-add-per-allele", "5"),
    ("artifical-haplotype-filtering-kmer-size", "10"),
    ("pileup-detection-snp-alt-threshold", "0.1"),
    ("pileup-detection-indel-alt-threshold", "0.1"),
    ("pileup-detection-absolute-alt-depth", "0.0"),
    (
        "pileup-detection-snp-adjacent-to-assembled-indel-range",
        "5",
    ),
    ("pileup-detection-snp-basequality-filter", "12"),
    ("pileup-detection-bad-read-tolerance", "0.0"),
    ("pileup-detection-proper-pair-read-badness", "true"),
    (
        "pileup-detection-edit-distance-read-badness-threshold",
        "0.08",
    ),
    ("pileup-detection-chimeric-read-badness", "true"),
    ("pileup-detection-template-mean-badness-threshold", "0.0"),
    ("pileup-detection-template-std-badness-threshold", "0.0"),
    (
        "pileup-detection-filter-assembly-alt-bad-read-tolerance",
        "0.0",
    ),
    (
        "pileup-detection-edit-distance-read-badness-for-assembly-filtering-threshold",
        "0.12",
    ),
    // AssemblyBasedCallerArgumentCollection
    ("bam-output", "null"),
    ("bam-writer-type", "CALLED_HAPLOTYPES"),
    ("alm-path", "null"),
    ("alm-interval", "null"),
    ("dont-use-soft-clipped-bases", "false"),
    ("override-fragment-softclip-check", "false"),
    ("min-base-quality-score", "10"),
    ("smith-waterman", "FASTEST_AVAILABLE"),
    ("emit-ref-confidence", "NONE"),
    ("max-mnp-distance", "0"),
    ("alleles", "null"),
    ("force-call-filtered-alleles", "false"),
    ("reference-model-deletion-quality", "30"),
    ("soft-clip-low-quality-ends", "false"),
    ("allele-informative-reads-overlap-margin", "2"),
    ("smith-waterman-dangling-end-match-value", "25"),
    ("smith-waterman-dangling-end-mismatch-penalty", "-50"),
    ("smith-waterman-dangling-end-gap-open-penalty", "-110"),
    ("smith-waterman-dangling-end-gap-extend-penalty", "-6"),
    ("smith-waterman-haplotype-to-reference-match-value", "200"),
    (
        "smith-waterman-haplotype-to-reference-mismatch-penalty",
        "-150",
    ),
    (
        "smith-waterman-haplotype-to-reference-gap-open-penalty",
        "-260",
    ),
    (
        "smith-waterman-haplotype-to-reference-gap-extend-penalty",
        "-11",
    ),
    ("smith-waterman-read-to-haplotype-match-value", "10"),
    ("smith-waterman-read-to-haplotype-mismatch-penalty", "-15"),
    ("smith-waterman-read-to-haplotype-gap-open-penalty", "-30"),
    ("smith-waterman-read-to-haplotype-gap-extend-penalty", "-5"),
    ("flow-assembly-collapse-hmer-size", "0"),
    ("flow-assembly-collapse-partial-mode", "false"),
    ("flow-filter-alleles", "false"),
    ("flow-filter-alleles-qual-threshold", "30.0"),
    ("flow-filter-alleles-sor-threshold", "3.0"),
    ("flow-filter-lone-alleles", "false"),
    ("flow-filter-alleles-debug-graphs", "false"),
    // HaplotypeCaller
    ("output", "null"),
    // AssemblyRegionArgumentCollection
    ("min-assembly-region-size", "50"),
    ("max-assembly-region-size", "300"),
    ("active-probability-threshold", "0.002"),
    ("max-prob-propagation-distance", "50"),
    ("force-active", "false"),
    ("assembly-region-padding", "100"),
    ("padding-around-indels", "75"),
    ("padding-around-snps", "20"),
    ("padding-around-strs", "75"),
    ("max-extension-into-assembly-region-padding-legacy", "25"),
    ("max-reads-per-alignment-start", "50"),
    ("enable-legacy-assembly-region-trimming", "false"),
    // AssemblyRegionWalker
    ("assembly-region-out", "null"),
];

#[cfg(feature = "htsjdk-jni")]
pub(super) fn command_line(
    env: &mut JNIEnv,
    fields: &[Argument],
    explicit: &[(&Argument, Vec<String>)],
    display: &program::ArgumentDisplay,
    config: &crate::gatk_config::GATKConfig,
    selection: &annotations::DefaultGATKVariantAnnotationArgumentCollection,
    plugins: &plugins::GATKAnnotationPluginDescriptor,
) -> HtsResult<String> {
    let supplied = |name| explicit.iter().any(|(f, _)| f.name == name);
    let mut declarations = Vec::with_capacity(320);
    // HaplotypeCallerArgumentCollection.GVCFGQBands and
    // ReadThreadingAssemblerArgumentCollection.kmerSizes are Java Lists.
    for &(name, value) in DECLARATIONS {
        match name {
            "gvcf-gq-bands" if !supplied(name) => {
                declarations.extend(DEFAULT_GQ_LABELS.iter().map(|&v| (name, v)))
            }
            "kmer-size" if !supplied(name) => declarations.extend([(name, "10"), (name, "25")]),
            _ => declarations.push((name, value)),
        }
    }
    // HaplotypeCaller declares output before the assembly arguments. MappingQualityReadFilter
    // is already enabled by the tool, with the higher HC-specific threshold.
    for &(name, value) in &crate::gatk_tool::DECLARATIONS[1..] {
        declarations.push((
            name,
            if name == "minimum-mapping-quality" {
                "20"
            } else {
                value
            },
        ));
    }
    declarations.extend(
        annotations::ARGUMENTS
            .iter()
            .map(|f| (f.name, if f.kind == "Boolean" { "false" } else { "null" })),
    );
    declarations.extend(plugins::ARGUMENTS.iter().map(|f| (f.name, "null")));
    for (field, owner) in plugins::DEPENDENT {
        if plugins.isDependentArgumentAllowed(selection, owner) {
            let value = match field.name {
                "dirichlet-prior-pseudo-count" | "pseudo-count-weight-decay-rate" => "1.0",
                "denovo-parent-gq-threshold" => "20",
                "denovo-depth-threshold" => "0",
                _ => "false",
            };
            declarations.push((field.name, value));
        }
    }
    // Keep defaults for HC settings not exposed by this CLI. These display-only
    // descriptors never participate in argument parsing or enable an option.
    let mut metadata = fields.to_vec();
    for field in &mut metadata {
        if matches!(
            field.name,
            "minimum-mapping-quality" | "maximum-mapping-quality"
        ) {
            field.cardinality = Cardinality::Optional;
        }
    }
    for &(name, value) in &declarations {
        if value != "null" && !metadata.iter().any(|f| f.name == name) {
            metadata.push(arg(name, "", "String", Cardinality::Optional));
        }
    }
    let mut rendered = program::ArgumentDisplay(display.0.clone());
    for (field, values) in explicit {
        if field.kind == "Byte" && !rendered.0.contains_key(field.name) {
            let mut terms = Vec::new();
            for raw in values {
                let raw = env.new_string(raw)?;
                let byte = env
                    .call_static_method(
                        "java/lang/Byte",
                        "valueOf",
                        "(Ljava/lang/String;)Ljava/lang/Byte;",
                        &[(&raw).into()],
                    )?
                    .l()?;
                let value = crate::reference_types::text(env, &byte, "toString")?;
                terms.push(format!("--{} {}", field.name, value));
            }
            rendered.0.insert(field.name, terms);
        }
    }
    program::getCommandLine(
        env,
        "HaplotypeCaller",
        &declarations,
        &metadata,
        config,
        explicit,
        &rendered,
    )
}
