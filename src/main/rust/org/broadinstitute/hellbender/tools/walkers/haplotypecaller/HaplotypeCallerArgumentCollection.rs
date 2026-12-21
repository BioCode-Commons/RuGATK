//! HaplotypeCaller settings used by ordinary assembly and reference output.
#![allow(non_snake_case)]

use crate::{
    haplotype_caller_engine::{GenotypingReadArguments, DEFAULT_READ_QUALITY_FILTER_THRESHOLD},
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    flow_based_alignment_argument_collection::{
        FlowBasedAlignmentArgumentCollection, EXACT_MATCHING_LONG_NAME,
        FLOW_LIKELIHOOD_OPTIMIZED_COMP_LONG_NAME, FLOW_LIKELIHOOD_PARALLEL_THREADS_LONG_NAME,
        TRIM_TO_HAPLOTYPE_LONG_NAME,
    },
    flow_based_argument_collection::{
        DISALLOW_LARGER_PROBS_LONG_NAME, FILLING_VALUE_LONG_NAME, FLOW_KEEP_BOUNDARY_FLOWS_LONG_NAME,
        FLOW_MATRIX_MODS_LONG_NAME, FLOW_ORDER_CYCLE_LENGTH_LONG_NAME, FLOW_USE_T0_TAG,
        LUMP_PROBS_LONG_NAME, NUMBER_OF_POSSIBLE_PROBS_LONG_NAME, PROB_SF_LONG_NAME,
        REMOVE_LONGER_THAN_ONE_INDELS_LONG_NAME, REMOVE_ONE_TO_ZERO_PROBS_LONG_NAME,
        REPORT_INS_OR_DEL_LONG_NAME, RETAIN_MAX_N_PROBS_BASE_LONG_NAME, SYMMETRIC_INDELS_LONG_NAME,
    },
    reference_types::HtsResult,
    standard_caller_argument_collection::StandardCallerArgumentCollection,
};

pub const DRAGEN_3412_GATK_MODE_LONG_NAME: &str = "dragen-mode";
pub const DRAGEN_378_GATK_MODE_LONG_NAME: &str = "dragen-378-concordance-mode";
pub const FLOW_GATK_MODE_LONG_NAME: &str = "flow-mode";
pub const APPLY_BQD_LONG_NAME: &str = "apply-bqd";
pub const APPLY_FRD_LONG_NAME: &str = "apply-frd";
pub const MAX_EFFECTIVE_DEPTH_ADJUSTMENT_FOR_FRD_LONG_NAME: &str = "max-effective-depth-adjustment-for-frd";

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum FlowMode {
    NONE,
    STANDARD,
    ADVANCED,
    Null,
}

impl FlowMode {
    pub fn getNameValuePairs(self) -> HtsResult<Vec<(&'static str, &'static str)>> {
        const STANDARD: &[(&str, &str)] = &[
            ("mbq", "0"),
            ("flow-filter-alleles", "true"),
            ("flow-filter-alleles-sor-threshold", "3"),
            ("flow-assembly-collapse-hmer-size", "-1"),
            ("override-fragment-softclip-check", "true"),
            (FLOW_LIKELIHOOD_PARALLEL_THREADS_LONG_NAME, "2"),
            (FLOW_LIKELIHOOD_OPTIMIZED_COMP_LONG_NAME, "true"),
            ("likelihood-calculation-engine", "FlowBased"),
        ];
        const ADVANCED: &[(&str, &str)] = &[
            ("adaptive-pruning", "true"),
            ("pruning-lod-threshold", "3.0"),
            ("enable-dynamic-read-disqualification-for-genotyping", "true"),
            ("dynamic-read-disqualification-threshold", "10"),
            (APPLY_FRD_LONG_NAME, "true"),
            ("minimum-mapping-quality", "1"),
            ("mapping-quality-threshold-for-genotyping", "1"),
        ];
        match self {
            Self::NONE => Ok(Vec::new()),
            Self::STANDARD => Ok(STANDARD.to_vec()),
            // The child settings precede the inherited preset in the notice.
            Self::ADVANCED => Ok([ADVANCED, STANDARD].concat()),
            Self::Null => Err(Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection$FlowMode.getNameValuePairs()" because "this.hcArgs.flowMode" is null"#.into())),
        }
    }
}

pub const GQ_BAND_LONG_NAME: &str = "gvcf-gq-bands";
pub const GQ_BAND_SHORT_NAME: &str = "GQB";
pub const OUTPUT_BLOCK_LOWER_BOUNDS: &str = "floor-blocks";
pub const PLOIDY_REGIONS_NAME: &str = "ploidy-regions";
pub const STEPWISE_FITLERING_ARGUMENT: &str = "use-flow-aligner-for-stepwise-hc-filtering";

#[derive(Clone)]
pub struct HaplotypeCallerArgumentCollection<'a> {
    pub standardArgs: StandardCallerArgumentCollection<'a>,
    pub fbargs: FlowBasedAlignmentArgumentCollection,
    pub assemblyArgs: AssemblyBasedCallerArgumentCollection<'a>,
    pub ploidyRegions: Option<crate::feature_input::FeatureInput<'a>>,
    pub GVCFGQBands: Vec<i32>,
    pub sampleNameToUse: Option<String>,
    pub floorBlocks: bool,
    pub indelSizeToEliminateInRefModel: i32,
    pub activeRegionAltMultiplier: f64,
    pub doNotRunPhysicalPhasing: bool,
    pub dragen3412mode: Option<bool>,
    pub dragen378Mode: Option<bool>,
    pub flowMode: FlowMode,
    pub applyBQD: bool,
    pub applyFRD: bool,
    pub maxEffectiveDepthAdjustment: i32,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<String>,
    pub dontGenotype: bool,
    pub stepwiseFiltering: bool,
    pub useFilteredReadMapForAnnotations: bool,
    pub disableSpanningEventGenotyping: bool,
    pub disableOptimizations: bool,
    pub justDetermineActiveRegions: bool,
    pub doNotCorrectOverlappingBaseQualities: bool,
}
impl HaplotypeCallerArgumentCollection<'_> {
    pub fn isFlowBasedCallingMode(&self) -> bool {
        self.flowMode != FlowMode::NONE
    }

    pub fn isDragenGATKMode(&self) -> HtsResult<bool> {
        let unbox = |value: Option<bool>, name: &str| value.ok_or_else(|| {
            Failure(3, format!(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.{name}" is null"#))
                .at_runtime(&[crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection",
                    "isDragenGATKMode", "HaplotypeCallerArgumentCollection.java", 329,
                )])
        });
        Ok(unbox(self.dragen3412mode, "dragen3412mode")? || unbox(self.dragen378Mode, "dragen378Mode")?)
    }

    pub fn new(env: &mut jni::JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            standardArgs: StandardCallerArgumentCollection::default(),
            fbargs: FlowBasedAlignmentArgumentCollection::default(),
            assemblyArgs: AssemblyBasedCallerArgumentCollection::new(env)?,
            ploidyRegions: None,
            GVCFGQBands: (1..=60).chain([70, 80, 90, 99]).collect(),
            sampleNameToUse: None,
            floorBlocks: false,
            indelSizeToEliminateInRefModel: 10,
            activeRegionAltMultiplier: 1.0,
            doNotRunPhysicalPhasing: false,
            dragen3412mode: Some(false),
            dragen378Mode: Some(false),
            flowMode: FlowMode::NONE,
            applyBQD: false,
            applyFRD: false,
            maxEffectiveDepthAdjustment: 0,
            mappingQualityThreshold: DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
            keepRG: None,
            dontGenotype: false,
            stepwiseFiltering: false,
            useFilteredReadMapForAnnotations: false,
            disableSpanningEventGenotyping: false,
            disableOptimizations: false,
            justDetermineActiveRegions: false,
            doNotCorrectOverlappingBaseQualities: false,
        })
    }

    /// Each genotyper owns its configuration. JNI handles in these settings
    /// point to read-only inputs. Setters replace the handle on the local copy.
    pub fn copyWithNewPloidy(&self, ploidy: i32) -> Self {
        let mut newArgsWithNewPloidy = self.clone();
        newArgsWithNewPloidy.standardArgs.genotypeArgs.samplePloidy = ploidy;
        newArgsWithNewPloidy
    }

    pub fn genotypingReadArguments(&self) -> GenotypingReadArguments<'_> {
        GenotypingReadArguments {
            mappingQualityThreshold: self.mappingQualityThreshold,
            keepRG: self.keepRG.as_deref(),
            dontGenotype: self.dontGenotype,
        }
    }
}

// This layer receives the shared Barclay parser's values, including its aliases,
// collection clearing, option files, and StrictBooleanConverter results.
use crate::{
    command_line_program::{self as program, Argument, ArgumentExceptionSite as At, Cardinality},
    reference_types::Failure,
    variant_walker::arguments::arg,
};
use jni::{objects::GlobalRef, JNIEnv};

pub(crate) struct Value<'a> {
    pub(crate) field: &'a Argument,
    pub(crate) values: &'a [String],
}
impl Value<'_> {
    fn scalar(&self) -> HtsResult<&str> {
        self.values.first().map(String::as_str).ok_or_else(|| {
            At::PrimitiveNull.error(Failure(
                1,
                format!(
                    "Illegal argument value: Argument '{}' is not a nullable argument type.",
                    program::alias(self.field)
                ),
            ))
        })
    }

    fn boxedBoolean(&self, env: &mut JNIEnv) -> HtsResult<Option<bool>> {
        if self.values.is_empty() { Ok(None) } else { self.flag(env).map(Some) }
    }
    pub(crate) fn flag(&self, _: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.scalar()? == "true")
    }
    pub(crate) fn integer(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        program::integerValue(env, self.field, Some(self.scalar()?)).map_err(|e| {
            if e.0 == 1 {
                At::InvalidNumber.error(e)
            } else {
                e
            }
        })
    }
    fn integers(&self, env: &mut JNIEnv) -> HtsResult<Vec<i32>> {
        self.values
            .iter()
            .map(|v| {
                env.with_local_frame(4, |env| {
                    program::integerValue(env, self.field, Some(v)).map_err(|e| {
                        if e.0 == 1 {
                            At::InvalidCollectionNumber.error(e)
                        } else {
                            e
                        }
                    })
                })
            })
            .collect()
    }

    fn score(&self, env: &mut JNIEnv, minimum: bool) -> HtsResult<i32> {
        let n = self.integer(env)?;
        if if minimum { n < 0 } else { n > 0 } {
            let side = if minimum { "minimum" } else { "maximum" };
            return Err(At::OutOfRange.error(Failure(
                1,
                format!(
                    "Argument {} has a bad value: {n}. {side} allowed value 0",
                    self.field.name
                ),
            )));
        }
        Ok(n)
    }
    fn scoreMatch(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        self.score(env, true)
    }
    fn scorePenalty(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        self.score(env, false)
    }

    fn number<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        class: &str,
        method: &str,
        signature: &str,
    ) -> HtsResult<jni::objects::JValueOwned<'j>> {
        let raw = self.scalar()?;
        let text = env.new_string(raw)?;
        let value = env.call_static_method(class, method, signature, &[(&text).into()]);
        match value {
            Ok(value) => Ok(value),
            Err(error) => {
                if env.exception_check()? {
                    let thrown = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&thrown, "java/lang/NumberFormatException")? {
                        return Err(At::InvalidNumber.error(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing '{}' from the string '{raw}'.",self.field.name,self.field.kind))));
                    }
                    env.throw(thrown)?;
                }
                Err(error.into())
            }
        }
    }
    fn byte(&self, env: &mut JNIEnv) -> HtsResult<i8> {
        Ok(self
            .number(env, "java/lang/Byte", "parseByte", "(Ljava/lang/String;)B")?
            .b()?)
    }
    pub(crate) fn double(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        Ok(self
            .number(
                env,
                "java/lang/Double",
                "parseDouble",
                "(Ljava/lang/String;)D",
            )?
            .d()?)
    }
    fn nullableDouble(&self, env: &mut JNIEnv) -> HtsResult<Option<f64>> {
        self.values.first().map(|_| self.double(env)).transpose()
    }
    fn float(&self, env: &mut JNIEnv) -> HtsResult<f32> {
        Ok(self
            .number(
                env,
                "java/lang/Float",
                "parseFloat",
                "(Ljava/lang/String;)F",
            )?
            .f()?)
    }
    fn string(&self, _: &mut JNIEnv) -> HtsResult<Option<String>> {
        Ok(self.values.first().cloned())
    }
    fn path(&self, env: &mut JNIEnv) -> HtsResult<Option<String>> {
        program::validateGATKPaths(env, self.field, self.values)?;
        self.string(env)
    }
    fn javaString(&self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        self.values
            .first()
            .map(|s| Ok(env.new_global_ref(env.new_string(s)?)?))
            .transpose()
    }
    fn file(&self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        self.values
            .first()
            .map(|s| {
                let path = env.new_string(s)?;
                let file =
                    env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
                Ok(env.new_global_ref(file)?)
            })
            .transpose()
    }
}

macro_rules! enum_value {
    ($method:ident, $ty:path, $($item:ident),+) => {
        impl Value<'_> {
            pub(crate) fn $method(&self,_:&mut JNIEnv)->HtsResult<$ty>{
                use $ty as Kind;
                let raw=self.scalar()?;
                match raw {
                    $(stringify!($item) => Ok(Kind::$item),)+
                    _=>{
                        let choices=[$(stringify!($item)),+].join(", ");
                        Err(At::InvalidEnum.error(Failure(1,format!("Argument {} has a bad value: {raw}. '{raw}' is not a valid value for {}. Allowed values are Possible values: {{{choices}}} ",self.field.name,self.field.kind))))
                    }
                }
            }
        }
    };
}

// The stand-alone flow walker owns these two argument collections directly.
// Share the declarations and conversion rules without constructing an assembly caller.
macro_rules! alignment_option {
    (declare $fields:ident, $arg:expr; fbargs.$($field:ident).+) => { $fields.push($arg) };
    (declare $fields:ident, $arg:expr; assemblyArgs.likelihoodArgs.$($field:ident).+) => { $fields.push($arg) };
    (declare $fields:ident, $arg:expr; $($field:ident).+) => {};
    (bind $fb:ident, $args:ident, $value:expr; fbargs.$($field:ident).+) => { $fb.$($field).+ = $value };
    (bind $fb:ident, $args:ident, $value:expr; assemblyArgs.likelihoodArgs.$($field:ident).+) => { $args.$($field).+ = $value };
    (bind $fb:ident, $args:ident, $value:expr; $($field:ident).+) => { return Ok(false) };
}

// Keep the registration and destination of each field together.
macro_rules! options {
    ($($name:tt, $short:literal, $kind:literal, $card:ident => $($dst:ident).+ : $method:ident;)+) => {
        pub(crate) const ARGUMENTS:&[Argument]=&[$(arg($name,$short,$kind,Cardinality::$card)),+];
        pub(crate) fn addAlignmentArguments(fields: &mut Vec<Argument>) {
            $(alignment_option!(declare fields, arg($name, $short, $kind, Cardinality::$card); $($dst).+);)+
        }

        impl Value<'_> {
            pub(crate) fn bindAlignment(
                &self,
                env: &mut JNIEnv,
                fbargs: &mut FlowBasedAlignmentArgumentCollection,
                likelihoodArgs: &mut crate::likelihood_engine_argument_collection::LikelihoodEngineArgumentCollection,
            ) -> HtsResult<bool> {
                env.with_local_frame(16, |env| {
                    match self.field.name {
                        $($name => alignment_option!(bind fbargs, likelihoodArgs, self.$method(env)?; $($dst).+),)+
                        _ => return Ok(false),
                    }
                    Ok(true)
                })
            }
        }

        impl HaplotypeCallerArgumentCollection<'_> {
            pub(crate) fn bind(&mut self,env:&mut JNIEnv,field:&Argument,values:&[String])->HtsResult<bool> {
                // Barclay clears nullable enum fields on an explicit null. Do
                // not offer null as an additional named choice in enum errors.
                if field.name == FLOW_GATK_MODE_LONG_NAME && values.is_empty() {
                    self.flowMode = FlowMode::Null;
                    return Ok(true);
                }
                if field.name == "pair-hmm-implementation" {
                    self.assemblyArgs.likelihoodArgs.pairHMMIsNull = values.is_empty();
                    if values.is_empty() {
                        return Ok(true);
                    }
                } else if field.name == "emit-ref-confidence" && values.is_empty() {
                    self.assemblyArgs.emitReferenceConfidence =
                        crate::reference_confidence_mode::ReferenceConfidenceMode::Null;
                    return Ok(true);
                }
                let value=Value{field,values};
                env.with_local_frame(16,|env|{
                    match field.name {
                        $($name=>self.$($dst).+ = value.$method(env)?,)+
                        _=>return Ok(false),
                    }
                    Ok(true)
                })
            }
        }
    };
}
enum_value!(pdPairHMM, crate::pd_pairhmm::Implementation, LOGLESS_CACHING, AVX_LOGLESS_CACHING, FASTEST_AVAILABLE);
enum_value!(avxLevel, crate::pd_pairhmm_native_argument_collection::AVXLevel, FASTEST_AVAILABLE, SCALAR, AVX2, AVX512);
enum_value!(openMPSetting, crate::pd_pairhmm_native_argument_collection::OpenMPSetting, FASTEST_AVAILABLE, ENABLE, DISABLE);
enum_value!(flowMode, self::FlowMode, NONE, STANDARD, ADVANCED);
enum_value!(
    genotypeAssignmentMethod,
    crate::genotype_assignment_method::GenotypeAssignmentMethod,
    SET_TO_NO_CALL,
    USE_PLS_TO_ASSIGN,
    USE_POSTERIORS_ANNOTATION,
    SET_TO_NO_CALL_NO_ANNOTATIONS,
    BEST_MATCH_TO_ORIGINAL,
    DO_NOT_ASSIGN_GENOTYPES,
    USE_POSTERIOR_PROBABILITIES,
    PREFER_PLS
);
enum_value!(
    outputMode,
    crate::output_mode::OutputMode,
    EMIT_VARIANTS_ONLY,
    EMIT_ALL_CONFIDENT_SITES,
    EMIT_ALL_ACTIVE_SITES
);
enum_value!(
    likelihoodEngineImplementation,
    crate::read_likelihood_calculation_engine::Implementation,
    PairHMM,
    FlowBased,
    FlowBasedHMM
);
enum_value!(
    pairHMM,
    crate::pairhmm_factory::Implementation,
    EXACT,
    ORIGINAL,
    LOGLESS_CACHING,
    AVX_LOGLESS_CACHING,
    AVX_LOGLESS_CACHING_OMP,
    FASTEST_AVAILABLE
);
enum_value!(
    pcrErrorModel,
    crate::pairhmm_likelihood_calculation_engine::PCRErrorModel,
    NONE,
    HOSTILE,
    AGGRESSIVE,
    CONSERVATIVE
);
enum_value!(
    bamWriterType,
    crate::assembly_based_caller_argument_collection::WriterType,
    ALL_POSSIBLE_HAPLOTYPES,
    CALLED_HAPLOTYPES,
    NO_HAPLOTYPES,
    CALLED_HAPLOTYPES_NO_READS
);
enum_value!(
    smithWatermanImplementation,
    crate::smith_waterman_aligner::Implementation,
    FASTEST_AVAILABLE,
    AVX_ENABLED,
    JAVA
);
enum_value!(
    emitReferenceConfidence,
    crate::reference_confidence_mode::ReferenceConfidenceMode,
    NONE,
    BP_RESOLUTION,
    GVCF
);

options! {
    "use-posteriors-to-calculate-qual", "gp-qual", "Boolean", Bool => standardArgs.genotypeArgs.usePosteriorProbabilitiesToCalculateQual: flag;
    "dont-use-dragstr-priors", "", "Boolean", Bool => standardArgs.genotypeArgs.dontUseDragstrPriors: flag;
    "use-new-qual-calculator", "new-qual", "Boolean", BoolTrue => standardArgs.genotypeArgs.useNewAFCalculator: flag;
    "annotate-with-num-discovered-alleles", "", "Boolean", Bool => standardArgs.genotypeArgs.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED: flag;
    "heterozygosity", "", "Double", Optional => standardArgs.genotypeArgs.snpHeterozygosity: nullableDouble;
    "indel-heterozygosity", "", "Double", Optional => standardArgs.genotypeArgs.indelHeterozygosity: double;
    "heterozygosity-stdev", "", "Double", Optional => standardArgs.genotypeArgs.heterozygosityStandardDeviation: double;
    "standard-min-confidence-threshold-for-calling", "stand-call-conf", "Double", Optional => standardArgs.genotypeArgs.standardConfidenceForCalling: double;
    "max-alternate-alleles", "", "Integer", Optional => standardArgs.genotypeArgs.maxAlternateAlleles: integer;
    "max-genotype-count", "", "Integer", Optional => standardArgs.genotypeArgs.maxGenotypeCount: integer;
    "sample-ploidy", "ploidy", "Integer", Optional => standardArgs.genotypeArgs.samplePloidy: integer;
    "num-reference-samples-if-no-call", "", "Integer", Optional => standardArgs.genotypeArgs.numRefIfMissing: integer;
    "genotype-assignment-method", "gam", "GenotypeAssignmentMethod", Optional => standardArgs.genotypeArgs.genotypeAssignmentMethod: genotypeAssignmentMethod;
    "contamination-fraction-to-filter", "contamination", "Double", Optional => standardArgs.CONTAMINATION_FRACTION: double;
    "contamination-fraction-per-sample-file", "contamination-file", "File", Optional => standardArgs.CONTAMINATION_FRACTION_FILE: file;
    "output-mode", "", "OutputMode", Optional => standardArgs.outputMode: outputMode;
    "all-site-pls", "", "Boolean", Bool => standardArgs.annotateAllSitesWithPLs: flag;
    FLOW_LIKELIHOOD_PARALLEL_THREADS_LONG_NAME, "", "Integer", Optional => fbargs.flowLikelihoodParallelThreads: integer;
    FLOW_LIKELIHOOD_OPTIMIZED_COMP_LONG_NAME, "", "Boolean", Bool => fbargs.flowLikelihoodOptimizedComp: flag;
    TRIM_TO_HAPLOTYPE_LONG_NAME, "", "Boolean", BoolTrue => fbargs.trimToHaplotype: flag;
    EXACT_MATCHING_LONG_NAME, "", "Boolean", Bool => fbargs.exactMatching: flag;
    FLOW_USE_T0_TAG, "", "Boolean", Bool => fbargs.useT0Tag: flag;
    REMOVE_LONGER_THAN_ONE_INDELS_LONG_NAME, "", "Boolean", Bool => fbargs.removeLongerThanOneIndels: flag;
    REMOVE_ONE_TO_ZERO_PROBS_LONG_NAME, "", "Boolean", Bool => fbargs.removeOneToZeroProbs: flag;
    NUMBER_OF_POSSIBLE_PROBS_LONG_NAME, "", "Integer", Optional => fbargs.probabilityQuantization: integer;
    FILLING_VALUE_LONG_NAME, "", "Double", Optional => fbargs.fillingValue: double;
    SYMMETRIC_INDELS_LONG_NAME, "", "Boolean", Bool => fbargs.symmetricIndels: flag;
    REPORT_INS_OR_DEL_LONG_NAME, "", "Boolean", Bool => fbargs.onlyInsOrDel: flag;
    DISALLOW_LARGER_PROBS_LONG_NAME, "", "Boolean", Bool => fbargs.disallowLargerProbs: flag;
    LUMP_PROBS_LONG_NAME, "", "Boolean", Bool => fbargs.lumpProbs: flag;
    RETAIN_MAX_N_PROBS_BASE_LONG_NAME, "", "Boolean", Bool => fbargs.retainMaxNProbs: flag;
    PROB_SF_LONG_NAME, "", "Integer", Optional => fbargs.probabilityScalingFactor: integer;
    FLOW_ORDER_CYCLE_LENGTH_LONG_NAME, "", "Integer", Optional => fbargs.flowOrderCycleLength: integer;
    FLOW_MATRIX_MODS_LONG_NAME, "", "String", Optional => fbargs.flowMatrixMods: javaString;
    FLOW_KEEP_BOUNDARY_FLOWS_LONG_NAME, "", "Boolean", Bool => fbargs.keepBoundaryFlows: flag;
    "sample-name", "ALIAS", "String", Optional => sampleNameToUse: string;
    "activeregion-alt-multiplier", "", "Double", Optional => activeRegionAltMultiplier: double;
    "gvcf-gq-bands", "GQB", "Integer", ManyOptional => GVCFGQBands: integers;
    "floor-blocks", "", "Boolean", Bool => floorBlocks: flag;
    "indel-size-to-eliminate-in-ref-model", "", "Integer", Optional => indelSizeToEliminateInRefModel: integer;
    "disable-optimizations", "", "Boolean", Bool => disableOptimizations: flag;
    "disable-spanning-event-genotyping", "", "Boolean", Bool => disableSpanningEventGenotyping: flag;
    DRAGEN_3412_GATK_MODE_LONG_NAME, "", "Boolean", Bool => dragen3412mode: boxedBoolean;
    DRAGEN_378_GATK_MODE_LONG_NAME, "", "Boolean", Bool => dragen378Mode: boxedBoolean;
    FLOW_GATK_MODE_LONG_NAME, "", "FlowMode", Optional => flowMode: flowMode;
    APPLY_BQD_LONG_NAME, "", "Boolean", Bool => applyBQD: flag;
    APPLY_FRD_LONG_NAME, "", "Boolean", Bool => applyFRD: flag;
    MAX_EFFECTIVE_DEPTH_ADJUSTMENT_FOR_FRD_LONG_NAME, "", "Integer", Optional => maxEffectiveDepthAdjustment: integer;
    "mapping-quality-threshold-for-genotyping", "", "Integer", Optional => mappingQualityThreshold: integer;
    "keep-rg", "", "String", Optional => keepRG: string;
    "just-determine-active-regions", "", "Boolean", Bool => justDetermineActiveRegions: flag;
    "dont-genotype", "", "Boolean", Bool => dontGenotype: flag;
    STEPWISE_FITLERING_ARGUMENT, "", "Boolean", Bool => stepwiseFiltering: flag;
    "do-not-run-physical-phasing", "", "Boolean", Bool => doNotRunPhysicalPhasing: flag;
    "do-not-correct-overlapping-quality", "", "Boolean", Bool => doNotCorrectOverlappingBaseQualities: flag;
    "use-filtered-reads-for-annotations", "", "Boolean", Bool => useFilteredReadMapForAnnotations: flag;
    "adaptive-pruning", "", "Boolean", Bool => assemblyArgs.assemblerArgs.useAdaptivePruning: flag;
    "do-not-recover-dangling-branches", "", "Boolean", Bool => assemblyArgs.assemblerArgs.doNotRecoverDanglingBranches: flag;
    "kmer-size", "", "Integer", ManyOptional => assemblyArgs.assemblerArgs.assemblerArgs.kmerSizes: integers;
    "dont-increase-kmer-sizes-for-cycles", "", "Boolean", Bool => assemblyArgs.assemblerArgs.assemblerArgs.dontIncreaseKmerSizesForCycles: flag;
    "allow-non-unique-kmers-in-ref", "", "Boolean", Bool => assemblyArgs.assemblerArgs.assemblerArgs.allowNonUniqueKmersInRef: flag;
    "num-pruning-samples", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.numPruningSamples: integer;
    "min-dangling-branch-length", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.minDanglingBranchLength: integer;
    "recover-all-dangling-branches", "", "Boolean", Bool => assemblyArgs.assemblerArgs.assemblerArgs.recoverAllDanglingBranches: flag;
    "max-num-haplotypes-in-population", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.maxNumHaplotypesInPopulation: integer;
    "min-pruning", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.minPruneFactor: integer;
    "adaptive-pruning-initial-error-rate", "", "Double", Optional => assemblyArgs.assemblerArgs.assemblerArgs.initialErrorRateForPruning: double;
    "pruning-lod-threshold", "", "Double", Optional => assemblyArgs.assemblerArgs.assemblerArgs.pruningLogOddsThreshold: double;
    "pruning-seeding-lod-threshold", "", "Double", Optional => assemblyArgs.assemblerArgs.assemblerArgs.pruningSeedingLogOddsThreshold: double;
    "max-unpruned-variants", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.maxUnprunedVariants: integer;
    "enable-legacy-graph-cycle-detection", "", "Boolean", Bool => assemblyArgs.assemblerArgs.assemblerArgs.enableLegacyGraphCycleDetection: flag;
    "num-matching-bases-in-dangling-end-to-recover", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.minMatchingBasesToDanglingEndRecovery: integer;
    "error-correction-log-odds", "", "Double", Optional => assemblyArgs.assemblerArgs.assemblerArgs.pileupErrorCorrectionLogOdds: double;
    "error-correct-reads", "", "Boolean", Bool => assemblyArgs.assemblerArgs.assemblerArgs.errorCorrectReads: flag;
    "kmer-length-for-read-error-correction", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.kmerLengthForReadErrorCorrection: integer;
    "min-observations-for-kmer-to-be-solid", "", "Integer", Optional => assemblyArgs.assemblerArgs.assemblerArgs.minObservationsForKmerToBeSolid: integer;
    "likelihood-calculation-engine", "", "Implementation", Optional => assemblyArgs.likelihoodArgs.likelihoodEngineImplementation: likelihoodEngineImplementation;
    "base-quality-score-threshold", "", "Byte", Optional => assemblyArgs.likelihoodArgs.BASE_QUALITY_SCORE_THRESHOLD: byte;
    "dragstr-params-path", "", "GATKPath", Optional => assemblyArgs.likelihoodArgs.dragstrParams: path;
    "dragstr-het-hom-ratio", "", "Integer", Optional => assemblyArgs.likelihoodArgs.dragstrHetHomRatio: integer;
    "dont-use-dragstr-pair-hmm-scores", "", "Boolean", Bool => assemblyArgs.likelihoodArgs.dontUseDragstrPairHMMScores: flag;
    "pair-hmm-gap-continuation-penalty", "", "Integer", Optional => assemblyArgs.likelihoodArgs.gcpHMM: integer;
    "expected-mismatch-rate-for-read-disqualification", "", "Double", Optional => assemblyArgs.likelihoodArgs.expectedErrorRatePerBase: double;
    "pair-hmm-implementation", "pairHMM", "Implementation", Optional => assemblyArgs.likelihoodArgs.pairHMM: pairHMM;
    "pcr-indel-model", "", "PCRErrorModel", Optional => assemblyArgs.likelihoodArgs.pcrErrorModel: pcrErrorModel;
    "phred-scaled-global-read-mismapping-rate", "", "Integer", Optional => assemblyArgs.likelihoodArgs.phredScaledGlobalReadMismappingRate: integer;
    "disable-symmetric-hmm-normalizing", "", "Boolean", Bool => assemblyArgs.likelihoodArgs.disableSymmetricallyNormalizeAllelesToReference: flag;
    "disable-cap-base-qualities-to-map-quality", "", "Boolean", Bool => assemblyArgs.likelihoodArgs.disableCapReadQualitiesToMapQ: flag;
    "enable-dynamic-read-disqualification-for-genotyping", "", "Boolean", Bool => assemblyArgs.likelihoodArgs.enableDynamicReadDisqualification: flag;
    "dynamic-read-disqualification-threshold", "", "Double", Optional => assemblyArgs.likelihoodArgs.readDisqualificationThresholdConstant: double;
    "pair-hmm-results-file", "", "GATKPath", Optional => assemblyArgs.likelihoodArgs.pairHmmResultsFile: path;
    "pileup-detection", "", "Boolean", Bool => assemblyArgs.pileupDetectionArgs.usePileupDetection: flag;
    "bam-output", "bamout", "String", Optional => assemblyArgs.bamOutputPath: javaString;
    "bam-writer-type", "", "WriterType", Optional => assemblyArgs.bamWriterType: bamWriterType;
    "alm-path", "", "String", Optional => assemblyArgs.alleleLikelihoodMatrixPath: javaString;
    "alm-interval", "", "String", Optional => assemblyArgs.alleleLikelihoodMatrixInterval: javaString;
    "dont-use-soft-clipped-bases", "", "Boolean", Bool => assemblyArgs.dontUseSoftClippedBases: flag;
    "override-fragment-softclip-check", "", "Boolean", Bool => assemblyArgs.overrideSoftclipFragmentCheck: flag;
    "min-base-quality-score", "mbq", "Byte", Optional => assemblyArgs.minBaseQualityScore: byte;
    "smith-waterman", "", "Implementation", Optional => assemblyArgs.smithWatermanImplementation: smithWatermanImplementation;
    "emit-ref-confidence", "ERC", "ReferenceConfidenceMode", Optional => assemblyArgs.emitReferenceConfidence: emitReferenceConfidence;
    "max-mnp-distance", "mnp-dist", "Integer", Optional => assemblyArgs.maxMnpDistance: integer;
    "force-call-filtered-alleles", "genotype-filtered-alleles", "Boolean", Bool => assemblyArgs.forceCallFiltered: flag;
    "reference-model-deletion-quality", "", "Byte", Optional => assemblyArgs.refModelDelQual: byte;
    "soft-clip-low-quality-ends", "", "Boolean", Bool => assemblyArgs.softClipLowQualityEnds: flag;
    "allele-informative-reads-overlap-margin", "", "Integer", Optional => assemblyArgs.informativeReadOverlapMargin: integer;
    "smith-waterman-dangling-end-match-value", "", "Integer", Optional => assemblyArgs.smithWatermanDanglingEndMatchValue: scoreMatch;
    "smith-waterman-dangling-end-mismatch-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanDanglingEndMismatchPenalty: scorePenalty;
    "smith-waterman-dangling-end-gap-open-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanDanglingEndGapOpenPenalty: scorePenalty;
    "smith-waterman-dangling-end-gap-extend-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanDanglingEndGapExtendPenalty: scorePenalty;
    "smith-waterman-haplotype-to-reference-match-value", "", "Integer", Optional => assemblyArgs.smithWatermanHaplotypeToReferenceMatchValue: scoreMatch;
    "smith-waterman-haplotype-to-reference-mismatch-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanHaplotypeToReferenceMismatchPenalty: scorePenalty;
    "smith-waterman-haplotype-to-reference-gap-open-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanHaplotypeToReferenceGapOpenPenalty: scorePenalty;
    "smith-waterman-haplotype-to-reference-gap-extend-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanHaplotypeToReferenceGapExtendPenalty: scorePenalty;
    "smith-waterman-read-to-haplotype-match-value", "", "Integer", Optional => assemblyArgs.smithWatermanReadToHaplotypeMatchValue: scoreMatch;
    "smith-waterman-read-to-haplotype-mismatch-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanReadToHaplotypeMismatchPenalty: scorePenalty;
    "smith-waterman-read-to-haplotype-gap-open-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanReadToHaplotypeGapOpenPenalty: scorePenalty;
    "smith-waterman-read-to-haplotype-gap-extend-penalty", "", "Integer", Optional => assemblyArgs.smithWatermanReadToHaplotypeGapExtendPenalty: scorePenalty;
    "flow-assembly-collapse-hmer-size", "", "Integer", Optional => assemblyArgs.flowAssemblyCollapseHKerSize: integer;
    "flow-assembly-collapse-partial-mode", "", "Boolean", Bool => assemblyArgs.flowAssemblyCollapsePartialMode: flag;
    "flow-filter-alleles", "", "Boolean", Bool => assemblyArgs.filterAlleles: flag;
    "flow-filter-alleles-qual-threshold", "", "Float", Optional => assemblyArgs.prefilterQualThreshold: float;
    "flow-filter-alleles-sor-threshold", "", "Float", Optional => assemblyArgs.prefilterSorThreshold: float;
    "flow-filter-lone-alleles", "", "Boolean", Bool => assemblyArgs.filterLoneAlleles: flag;
    "flow-filter-alleles-debug-graphs", "", "Boolean", Bool => assemblyArgs.writeFilteringGraphs: flag;
    "native-pair-hmm-threads", "", "Integer", Optional => assemblyArgs.likelihoodArgs.pairHMMNativeArgs.pairHmmNativeThreads: integer;
    "native-pair-hmm-use-double-precision", "", "Boolean", Bool => assemblyArgs.likelihoodArgs.pairHMMNativeArgs.useDoublePrecision: flag;
}
