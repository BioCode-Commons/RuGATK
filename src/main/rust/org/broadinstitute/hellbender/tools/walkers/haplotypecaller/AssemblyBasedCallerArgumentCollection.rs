//! Shared assembly caller settings, with the ordinary HC assembler and PairHMM.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    assembly_based_caller_utils::AssemblyReadArguments,
    feature_input::FeatureInput,
    haplotype_caller_read_threading_assembler_argument_collection::HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    read_threading_assembler::ReadThreadingAssembler,
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_types::HtsResult,
    smith_waterman::{
        Parameters, ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS, NEW_SW_PARAMETERS, STANDARD_NGS,
    },
    smith_waterman_aligner::{AlignmentResult, Implementation, SmithWatermanAligner},
};
use jni::{objects::GlobalRef, JNIEnv};

pub const USE_FILTERED_READS_FOR_ANNOTATIONS_LONG_NAME: &str = "use-filtered-reads-for-annotations";
pub const BAM_OUTPUT_LONG_NAME: &str = "bam-output";
pub const BAM_OUTPUT_SHORT_NAME: &str = "bamout";
pub const BAM_WRITER_TYPE_LONG_NAME: &str = "bam-writer-type";
pub const ALLELE_LIKELIHOOD_MATRIX_PATH: &str = "alm-path";
pub const ALLELE_LIKELIHOOD_MATRIX_INTERVAL: &str = "alm-interval";
pub const DONT_USE_SOFT_CLIPPED_BASES_LONG_NAME: &str = "dont-use-soft-clipped-bases";
pub const DO_NOT_RUN_PHYSICAL_PHASING_LONG_NAME: &str = "do-not-run-physical-phasing";
pub const MAX_MNP_DISTANCE_LONG_NAME: &str = "max-mnp-distance";
pub const MAX_MNP_DISTANCE_SHORT_NAME: &str = "mnp-dist";
pub const MIN_BASE_QUALITY_SCORE_LONG_NAME: &str = "min-base-quality-score";
pub const SMITH_WATERMAN_LONG_NAME: &str = "smith-waterman";
pub const FORCE_CALL_ALLELES_LONG_NAME: &str = "alleles";
pub const FORCE_CALL_FILTERED_ALLELES_LONG_NAME: &str = "force-call-filtered-alleles";
pub const FORCE_CALL_FILTERED_ALLELES_SHORT_NAME: &str = "genotype-filtered-alleles";
pub const EMIT_REF_CONFIDENCE_LONG_NAME: &str = "emit-ref-confidence";
pub const EMIT_REF_CONFIDENCE_SHORT_NAME: &str = "ERC";
pub const ALLELE_EXTENSION_LONG_NAME: &str = "allele-informative-reads-overlap-margin";
pub const PILEUP_DETECTION_LONG_NAME: &str = "pileup-detection";
pub const SMITH_WATERMAN_DANGLING_END_MATCH_VALUE_LONG_NAME: &str =
    "smith-waterman-dangling-end-match-value";
pub const SMITH_WATERMAN_DANGLING_END_MISMATCH_PENALTY_LONG_NAME: &str =
    "smith-waterman-dangling-end-mismatch-penalty";
pub const SMITH_WATERMAN_DANGLING_END_GAP_OPEN_PENALTY_LONG_NAME: &str =
    "smith-waterman-dangling-end-gap-open-penalty";
pub const SMITH_WATERMAN_DANGLING_END_GAP_EXTEND_PENALTY_LONG_NAME: &str =
    "smith-waterman-dangling-end-gap-extend-penalty";
pub const SMITH_WATERMAN_HAPLOTYPE_TO_REFERENCE_MATCH_VALUE_LONG_NAME: &str =
    "smith-waterman-haplotype-to-reference-match-value";
pub const SMITH_WATERMAN_HAPLOTYPE_TO_REFERENCE_MISMATCH_PENALTY_LONG_NAME: &str =
    "smith-waterman-haplotype-to-reference-mismatch-penalty";
pub const SMITH_WATERMAN_HAPLOTYPE_TO_REFERENCE_GAP_OPEN_PENALTY_LONG_NAME: &str =
    "smith-waterman-haplotype-to-reference-gap-open-penalty";
pub const SMITH_WATERMAN_HAPLOTYPE_TO_REFERENCE_GAP_EXTEND_PENALTY_LONG_NAME: &str =
    "smith-waterman-haplotype-to-reference-gap-extend-penalty";
pub const SMITH_WATERMAN_READ_TO_HAPLOTYPE_MATCH_VALUE_LONG_NAME: &str =
    "smith-waterman-read-to-haplotype-match-value";
pub const SMITH_WATERMAN_READ_TO_HAPLOTYPE_MISMATCH_PENALTY_LONG_NAME: &str =
    "smith-waterman-read-to-haplotype-mismatch-penalty";
pub const SMITH_WATERMAN_READ_TO_HAPLOTYPE_GAP_OPEN_PENALTY_LONG_NAME: &str =
    "smith-waterman-read-to-haplotype-gap-open-penalty";
pub const SMITH_WATERMAN_READ_TO_HAPLOTYPE_GAP_EXTEND_PENALTY_LONG_NAME: &str =
    "smith-waterman-read-to-haplotype-gap-extend-penalty";
pub const FLOW_ASSEMBLY_COLLAPSE_HMER_SIZE_LONG_NAME: &str = "flow-assembly-collapse-hmer-size";
pub const FLOW_ASSEMBLY_COLLAPSE_PARTIAL_MODE_LONG_NAME: &str =
    "flow-assembly-collapse-partial-mode";
pub const SOFT_CLIP_LOW_QUALITY_ENDS_LONG_NAME: &str = "soft-clip-low-quality-ends";
pub const MIN_BASE_QUALITY_SCORE_SHORT_NAME: &str = "mbq";
pub const OVERRIDE_FRAGMENT_SOFTCLIP_CHECK_LONG_NAME: &str = "override-fragment-softclip-check";
pub const FILTER_ALLELES: &str = "flow-filter-alleles";
pub const FILTER_ALLELES_QUAL_THRESHOLD: &str = "flow-filter-alleles-qual-threshold";
pub const FILTER_ALLELES_SOR_THRESHOLD: &str = "flow-filter-alleles-sor-threshold";
pub const FILTER_ALLELES_FILTER_LONE_ALLELES: &str = "flow-filter-lone-alleles";
pub const FILTER_ALLELES_DEBUG_GRAPH: &str = "flow-filter-alleles-debug-graphs";

pub const PREFILTER_QUAL_THRESHOLD: f32 = 30.0;
pub const PREFILTER_SOR_THRESHOLD: f32 = 3.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WriterType {
    ALL_POSSIBLE_HAPLOTYPES,
    CALLED_HAPLOTYPES,
    NO_HAPLOTYPES,
    CALLED_HAPLOTYPES_NO_READS,
}

/// Only the gate consumed by the ordinary calling path.
#[derive(Clone, Default)]
pub struct PileupDetectionOptions {
    pub usePileupDetection: bool,
}

#[derive(Clone)]
pub struct AssemblyBasedCallerArgumentCollection<'a> {
    pub assemblerArgs: HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    #[cfg(feature = "jdk-math")]
    pub likelihoodArgs: crate::likelihood_engine_argument_collection::LikelihoodEngineArgumentCollection,
    pub pileupDetectionArgs: PileupDetectionOptions,
    /// Nullable java.lang.Strings kept in the source JVM.
    pub bamOutputPath: Option<GlobalRef>,
    pub bamWriterType: WriterType,
    pub alleleLikelihoodMatrixPath: Option<GlobalRef>,
    pub alleleLikelihoodMatrixInterval: Option<GlobalRef>,
    pub dontUseSoftClippedBases: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub minBaseQualityScore: i8,
    pub smithWatermanImplementation: Implementation,
    pub emitReferenceConfidence: ReferenceConfidenceMode,
    pub maxMnpDistance: i32,
    pub alleles: Option<FeatureInput<'a>>,
    pub forceCallFiltered: bool,
    pub refModelDelQual: i8,
    pub softClipLowQualityEnds: bool,
    pub informativeReadOverlapMargin: i32,
    pub smithWatermanDanglingEndMatchValue: i32,
    pub smithWatermanDanglingEndMismatchPenalty: i32,
    pub smithWatermanDanglingEndGapOpenPenalty: i32,
    pub smithWatermanDanglingEndGapExtendPenalty: i32,
    pub smithWatermanHaplotypeToReferenceMatchValue: i32,
    pub smithWatermanHaplotypeToReferenceMismatchPenalty: i32,
    pub smithWatermanHaplotypeToReferenceGapOpenPenalty: i32,
    pub smithWatermanHaplotypeToReferenceGapExtendPenalty: i32,
    pub smithWatermanReadToHaplotypeMatchValue: i32,
    pub smithWatermanReadToHaplotypeMismatchPenalty: i32,
    pub smithWatermanReadToHaplotypeGapOpenPenalty: i32,
    pub smithWatermanReadToHaplotypeGapExtendPenalty: i32,

    pub flowAssemblyCollapseHKerSize: i32,
    pub flowAssemblyCollapsePartialMode: bool,
    pub filterAlleles: bool,
    pub prefilterQualThreshold: f32,
    pub prefilterSorThreshold: f32,
    pub filterLoneAlleles: bool,
    pub writeFilteringGraphs: bool,
}

impl<'a> AssemblyBasedCallerArgumentCollection<'a> {
    /// HaplotypeCaller's two abstract default providers.
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self::withDefaults(
            HaplotypeCallerReadThreadingAssemblerArgumentCollection::new(env)?,
            0,
        ))
    }

    pub fn withDefaults(
        assemblerArgs: HaplotypeCallerReadThreadingAssemblerArgumentCollection,
        maxMnpDistance: i32,
    ) -> Self {
        Self {
            assemblerArgs,
            #[cfg(feature = "jdk-math")]
            likelihoodArgs: Default::default(),
            pileupDetectionArgs: Default::default(),
            bamOutputPath: None,
            bamWriterType: WriterType::CALLED_HAPLOTYPES,
            alleleLikelihoodMatrixPath: None,
            alleleLikelihoodMatrixInterval: None,
            dontUseSoftClippedBases: false,
            overrideSoftclipFragmentCheck: false,
            minBaseQualityScore: 10,
            smithWatermanImplementation: Implementation::FASTEST_AVAILABLE,
            emitReferenceConfidence: ReferenceConfidenceMode::NONE,
            maxMnpDistance,
            alleles: None,
            forceCallFiltered: false,
            refModelDelQual: 30,
            softClipLowQualityEnds: false,
            informativeReadOverlapMargin: 2,
            smithWatermanDanglingEndMatchValue: STANDARD_NGS.match_value,
            smithWatermanDanglingEndMismatchPenalty: STANDARD_NGS.mismatch_penalty,
            smithWatermanDanglingEndGapOpenPenalty: STANDARD_NGS.gap_open_penalty,
            smithWatermanDanglingEndGapExtendPenalty: STANDARD_NGS.gap_extend_penalty,
            smithWatermanHaplotypeToReferenceMatchValue: NEW_SW_PARAMETERS.match_value,
            smithWatermanHaplotypeToReferenceMismatchPenalty: NEW_SW_PARAMETERS.mismatch_penalty,
            smithWatermanHaplotypeToReferenceGapOpenPenalty: NEW_SW_PARAMETERS.gap_open_penalty,
            smithWatermanHaplotypeToReferenceGapExtendPenalty: NEW_SW_PARAMETERS.gap_extend_penalty,
            smithWatermanReadToHaplotypeMatchValue: ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS
                .match_value,
            smithWatermanReadToHaplotypeMismatchPenalty: ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS
                .mismatch_penalty,
            smithWatermanReadToHaplotypeGapOpenPenalty: ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS
                .gap_open_penalty,
            smithWatermanReadToHaplotypeGapExtendPenalty: ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS
                .gap_extend_penalty,

            flowAssemblyCollapseHKerSize: 0,
            flowAssemblyCollapsePartialMode: false,
            filterAlleles: false,
            prefilterQualThreshold: PREFILTER_QUAL_THRESHOLD,
            prefilterSorThreshold: PREFILTER_SOR_THRESHOLD,
            filterLoneAlleles: false,
            writeFilteringGraphs: false,
        }
    }

    /// The ordinary assembler has no graph-debug output mode.
    pub fn createReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let mut assemblyEngine = self.assemblerArgs.makeReadThreadingAssembler()?;
        assemblyEngine.setMinBaseQualityToUseInAssembly(self.minBaseQualityScore);
        assemblyEngine.flowAssemblyCollapseHKerSize = self.flowAssemblyCollapseHKerSize;
        assemblyEngine.flowAssemblyCollapsePartialMode = self.flowAssemblyCollapsePartialMode;
        Ok(assemblyEngine)
    }

    pub fn assemblyReadArguments(
        &self,
        correctOverlappingBaseQualities: bool,
    ) -> AssemblyReadArguments {
        AssemblyReadArguments {
            minBaseQualityScore: self.minBaseQualityScore,
            dontUseSoftClippedBases: self.dontUseSoftClippedBases,
            overrideSoftclipFragmentCheck: self.overrideSoftclipFragmentCheck,
            correctOverlappingBaseQualities,
        }
    }

    pub fn getAligner(&self, env: &mut JNIEnv) -> AlignmentResult<SmithWatermanAligner> {
        SmithWatermanAligner::getAligner(env, self.smithWatermanImplementation)
    }

    pub fn getDanglingEndSWParameters(&self, env: &mut JNIEnv) -> HtsResult<Parameters> {
        parameters(
            env,
            Parameters::new(
                self.smithWatermanDanglingEndMatchValue,
                self.smithWatermanDanglingEndMismatchPenalty,
                self.smithWatermanDanglingEndGapOpenPenalty,
                self.smithWatermanDanglingEndGapExtendPenalty,
            ),
        )
    }

    pub fn getHaplotypeToReferenceSWParameters(&self, env: &mut JNIEnv) -> HtsResult<Parameters> {
        parameters(
            env,
            Parameters::new(
                self.smithWatermanHaplotypeToReferenceMatchValue,
                self.smithWatermanHaplotypeToReferenceMismatchPenalty,
                self.smithWatermanHaplotypeToReferenceGapOpenPenalty,
                self.smithWatermanHaplotypeToReferenceGapExtendPenalty,
            ),
        )
    }

    pub fn getReadToHaplotypeSWParameters(&self, env: &mut JNIEnv) -> HtsResult<Parameters> {
        parameters(
            env,
            Parameters::new(
                self.smithWatermanReadToHaplotypeMatchValue,
                self.smithWatermanReadToHaplotypeMismatchPenalty,
                self.smithWatermanReadToHaplotypeGapOpenPenalty,
                self.smithWatermanReadToHaplotypeGapExtendPenalty,
            ),
        )
    }
}

// The upstream getters construct SWParameters even before an alignment is requested.
// Keep constructor validation at that boundary, including the original exception.
fn parameters(env: &mut JNIEnv, p: Parameters) -> HtsResult<Parameters> {
    let object = env.new_object(
        "org/broadinstitute/gatk/nativebindings/smithwaterman/SWParameters",
        "(IIII)V",
        &[
            p.match_value.into(),
            p.mismatch_penalty.into(),
            p.gap_open_penalty.into(),
            p.gap_extend_penalty.into(),
        ],
    )?;
    env.delete_local_ref(object)?;
    Ok(p)
}
