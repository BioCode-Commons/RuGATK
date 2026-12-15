//! HaplotypeCallerEngine.isActive after the reference-confidence
//! calculation. The caller supplies the original per-locus likelihood vector.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::{ActivityProfileState, Type},
    allele_frequency_calculator::{AlleleFrequencyCalculator, ClusterMath},
    genotyping_engine::calculateSingleSampleRefVsAnyActiveStateProfileValue,
    instance_method::invoke,
    math_utils::maxElementIndex,
    reference_types::HtsResult,
    simple_interval::SimpleInterval,
};
use jni::{objects::JDoubleArray, JNIEnv};

const AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD: f64 = 6.0;

pub enum SingleSampleEvidence<'a> {
    ForcedAllele,
    EmptyPileup,
    RefVsAny {
        genotypeLikelihoods: &'a [f64],
        averageHQSoftClips: f64,
    },
}

/// GenotypeBuilder.PL(double[]) and Genotype.getLikelihoods() make this round
/// trip through HTSJDK's integer PLs before either probability is calculated.
fn likelihoods(env: &mut JNIEnv, values: &[f64]) -> HtsResult<Vec<f64>> {
    const GL: &str = "htsjdk/variant/variantcontext/GenotypeLikelihoods";
    env.with_local_frame(12, |env| {
        let raw = env.new_double_array(values.len() as i32)?;
        env.set_double_array_region(&raw, 0, values)?;
        let original = env
            .call_static_method(
                GL,
                "fromLog10Likelihoods",
                "([D)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                &[(&raw).into()],
            )?
            .l()?;
        let pls = invoke!(env, &original, "getAsPLs", "()[I", &[])?.l()?;
        let rounded = env
            .call_static_method(
                GL,
                "fromPLs",
                "([I)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                &[(&pls).into()],
            )?
            .l()?;
        let vector = JDoubleArray::from(invoke!(env, &rounded, "getAsVector", "()[D", &[])?.l()?);
        let mut result = vec![0.0; env.get_array_length(&vector)? as usize];
        env.get_double_array_region(&vector, 0, &mut result)?;
        Ok(result)
    })
}

pub fn isActiveSingleSample(
    math: &mut ClusterMath,
    calculator: &AlleleFrequencyCalculator,
    locus: SimpleInterval,
    evidence: SingleSampleEvidence<'_>,
) -> HtsResult<ActivityProfileState> {
    let (gl, average) = match evidence {
        SingleSampleEvidence::ForcedAllele => return ActivityProfileState::new(locus, 1.0),
        SingleSampleEvidence::EmptyPileup => return ActivityProfileState::new(locus, 0.0),
        SingleSampleEvidence::RefVsAny {
            genotypeLikelihoods,
            averageHQSoftClips,
        } => (
            likelihoods(math.env(), genotypeLikelihoods)?,
            averageHQSoftClips,
        ),
    };
    let probability =
        calculateSingleSampleRefVsAnyActiveStateProfileValue(math, calculator, Some(&gl))?;
    activityState(math.env(), locus, probability, average, &gl)
}

fn activityState(
    env: &mut JNIEnv,
    locus: SimpleInterval,
    probability: f64,
    average: f64,
    gl: &[f64],
) -> HtsResult<ActivityProfileState> {
    let state = if average > AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD {
        Type::HighQualitySoftClips
    } else {
        Type::None
    };
    let mut output =
        ActivityProfileState::withResult(env, locus, probability, state, Some(average))?;
    output.setOriginalActiveProb(gl[maxElementIndex(gl)?] - gl[0]);
    Ok(output)
}

use crate::{
    gatk_variant_context_utils::germline::noCallAlleles,
    gatk_vcf_constants::SpanningDeletionAlleles,
    genotype_assignment_method::GenotypeAssignmentMethod, genotype_gvcfs_engine::Caller,
    output_mode::OutputMode, reference_types::Failure,
    standard_caller_argument_collection::StandardCallerArgumentCollection,
};
use jni::objects::{GlobalRef, JObject, JString};

const MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY: f64 =
    4.0;
const MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY: i32 = 2;

pub struct ActiveRegionEvaluationGenotyper {
    caller: Caller,
    ploidy: i32,
    alleles: GlobalRef,
}
pub struct SampleLikelihoods<'a> {
    pub name: &'a JString<'a>,
    pub genotypeLikelihoods: &'a [f64],
}

pub fn initializeActiveRegionEvaluationGenotyperEngine(
    env: &mut JNIEnv,
    standardArgs: &StandardCallerArgumentCollection,
) -> HtsResult<ActiveRegionEvaluationGenotyper> {
    let mut args = StandardCallerArgumentCollection::default();
    args.copyStandardCallerArgsFrom(env, standardArgs)?;
    args.outputMode = OutputMode::EMIT_VARIANTS_ONLY;
    let confidence = &mut args.genotypeArgs.standardConfidenceForCalling;
    if *confidence
        > MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY
    {
        *confidence =
            MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY;
    }
    args.CONTAMINATION_FRACTION = 0.0;
    args.CONTAMINATION_FRACTION_FILE = None;
    let ploidy = args
        .genotypeArgs
        .samplePloidy
        .max(MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY);
    args.genotypeArgs.samplePloidy = ploidy;
    if !matches!(
        args.genotypeArgs.genotypeAssignmentMethod,
        GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN | GenotypeAssignmentMethod::PREFER_PLS
    ) {
        return Err(Failure(
            3,
            "Unsupported genotype assignment for active region evaluation".into(),
        ));
    }
    let caller = Caller::new(env, args, false)?;
    let alleles = env.with_local_frame(12, |env| -> HtsResult<_> {
        let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
        let pair = env.new_object_array(2, &class, JObject::null())?;
        for (i, base) in ["N", "<FAKE_ALT>"].into_iter().enumerate() {
            let name = env.new_string(base)?;
            let allele = env
                .call_static_method(
                    &class,
                    "create",
                    "(Ljava/lang/String;Z)Lhtsjdk/variant/variantcontext/Allele;",
                    &[(&name).into(), (i == 0).into()],
                )?
                .l()?;
            env.set_object_array_element(&pair, i as i32, allele)?;
        }
        let list = env
            .call_static_method(
                "java/util/Arrays",
                "asList",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&pair).into()],
            )?
            .l()?;
        Ok(env.new_global_ref(list)?)
    })?;
    Ok(ActiveRegionEvaluationGenotyper {
        caller,
        ploidy,
        alleles,
    })
}

impl ActiveRegionEvaluationGenotyper {
    pub fn samplePloidy(&self) -> i32 {
        self.ploidy
    }
    /// Preserve the iteration order from splitContextBySampleName. The original
    /// score is taken from the first sample, independently of the joint call.
    pub fn isActiveMultipleSamples<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        locus: SimpleInterval,
        samples: &[SampleLikelihoods],
        averageHQSoftClips: f64,
        spanning: &SpanningDeletionAlleles,
    ) -> HtsResult<(ActivityProfileState, JObject<'j>)> {
        let no_call = noCallAlleles(env, self.ploidy)?;
        let genotypes = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[(samples.len() as i32).into()],
            )?
            .l()?;
        for sample in samples {
            env.with_local_frame(10, |env| -> HtsResult<()> {
                let builder = env.new_object(
                    "htsjdk/variant/variantcontext/GenotypeBuilder",
                    "(Ljava/lang/String;)V",
                    &[sample.name.into()],
                )?;
                invoke!(
                    env,
                    &builder,
                    "alleles",
                    "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&no_call).into()]
                )?;
                let gl = env.new_double_array(sample.genotypeLikelihoods.len() as i32)?;
                env.set_double_array_region(&gl, 0, sample.genotypeLikelihoods)?;
                invoke!(
                    env,
                    &builder,
                    "PL",
                    "([D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&gl).into()]
                )?;
                let g = invoke!(
                    env,
                    &builder,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/Genotype;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    &genotypes,
                    "add",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                    &[(&g).into()]
                )?;
                Ok(())
            })?;
        }
        let source = env.new_string("HCisActive!")?;
        let contig = env.new_string(locus.getContig())?;
        let builder = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
            &[
                (&source).into(),
                (&contig).into(),
                i64::from(locus.getStart()).into(),
                i64::from(locus.getEnd()).into(),
                self.alleles.as_obj().into(),
            ],
        )?;
        invoke!(env,&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&genotypes).into()])?;
        let vc = invoke!(
            env,
            &builder,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?;
        let called = self.caller.calculateGenotypes(env, &vc, spanning)?;
        let probability = if called.is_null() {
            0.0
        } else {
            let qual = invoke!(env, &called, "getPhredScaledQual", "()D", &[])?.d()?;
            crate::quality_utils::qualToProb(env, qual)?
        };
        let first = invoke!(
            env,
            &genotypes,
            "get",
            "(I)Lhtsjdk/variant/variantcontext/Genotype;",
            &[0.into()]
        )?
        .l()?;
        let likelihoods = invoke!(
            env,
            &first,
            "getLikelihoods",
            "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
            &[]
        )?
        .l()?;
        let raw = JDoubleArray::from(invoke!(env, &likelihoods, "getAsVector", "()[D", &[])?.l()?);
        let mut gl = vec![0.0; env.get_array_length(&raw)? as usize];
        env.get_double_array_region(&raw, 0, &mut gl)?;
        let state = activityState(env, locus, probability, averageHQSoftClips, &gl)?;
        Ok((state, called))
    }
}

#[cfg(feature = "jdk-math")]
pub struct ActivityEvidence<'a, R: crate::read_pileup::SampleRead + ?Sized> {
    pub locus: SimpleInterval,
    pub pileup: Option<crate::read_pileup::ReadPileup<'a, R>>,
    pub assumedSingleSample: Option<&'a str>,
    pub forceCallingAllele: bool,
    pub referenceBase: u8,
    pub minBaseQualityScore: i8,
    pub activeRegionAltMultiplier: f64,
}

#[cfg(feature = "jdk-math")]
impl ActiveRegionEvaluationGenotyper {
    /// Pre-assembly path without optional pileup-based allele detection.
    /// The caller resolves local ploidy and filtered forced alleles first.
    pub fn isActive<
        R: crate::read_pileup::SampleRead + crate::pileup_element::PileupReadQualities + ?Sized,
    >(
        &mut self,
        math: &mut ClusterMath,
        model: &mut crate::reference_confidence_model::ReferenceConfidenceModel,
        evidence: ActivityEvidence<'_, R>,
        spanning: &SpanningDeletionAlleles,
    ) -> HtsResult<ActivityProfileState> {
        use crate::{
            alignment_context::splitContextBySampleName, math_utils::RunningAverage,
            read_pileup::ReadPileup,
        };
        let locus = evidence.locus;
        if evidence.forceCallingAllele {
            return ActivityProfileState::new(locus, 1.0);
        }
        let Some(pileup) = evidence.pileup.filter(|p| !p.elements().is_empty()) else {
            return ActivityProfileState::new(locus, 0.0);
        };
        let groups = splitContextBySampleName(math.env(), &pileup, evidence.assumedSingleSample)?;
        let mut average = RunningAverage::default();
        let mut results = Vec::with_capacity(groups.len());
        for group in &groups {
            let result = model
                .calcGenotypeLikelihoodsOfRefVsAny(
                    self.ploidy,
                    &ReadPileup::new(&group.elements),
                    evidence.referenceBase,
                    evidence.minBaseQualityScore,
                    Some(&mut average),
                    evidence.activeRegionAltMultiplier,
                )
                .map_err(|err| Failure(3, err.to_string()))?;
            results.push(result.genotypeLikelihoods);
        }
        if results.len() == 1 {
            return isActiveSingleSample(
                math,
                self.caller.alleleFrequencyCalculator(),
                locus,
                SingleSampleEvidence::RefVsAny {
                    genotypeLikelihoods: &results[0],
                    averageHQSoftClips: average.mean(),
                },
            );
        }
        math.env().with_local_frame(128, |env| -> HtsResult<_> {
            let names = groups
                .iter()
                .map(|g| env.new_string(g.name))
                .collect::<jni::errors::Result<Vec<_>>>()?;
            let samples = names
                .iter()
                .zip(&results)
                .map(|(name, gl)| SampleLikelihoods {
                    name,
                    genotypeLikelihoods: gl,
                })
                .collect::<Vec<_>>();
            let (state, _) =
                self.isActiveMultipleSamples(env, locus, &samples, average.mean(), spanning)?;
            Ok(state)
        })
    }
}

#[cfg(feature = "jdk-math")]
pub(crate) fn makeStandardHCReadFilters(
) -> crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor {
    let mut descriptor =
        crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor {
            tool_defaults: &[
                "MappingQualityReadFilter",
                "MappingQualityAvailableReadFilter",
                "MappedReadFilter",
                "NotSecondaryAlignmentReadFilter",
                "NotDuplicateReadFilter",
                "PassesVendorQualityCheckReadFilter",
                "NonZeroReferenceLengthAlignmentReadFilter",
                "GoodCigarReadFilter",
                "WellformedReadFilter",
            ],
            ..Default::default()
        };
    descriptor.numbers.insert("minimum-mapping-quality", 20.0);
    descriptor
}
#[cfg(feature = "jdk-math")]
pub fn makeStandardHCReadTransformer() -> crate::iupac_read_transformer::IUPACReadTransformer {
    crate::iupac_read_transformer::IUPACReadTransformer::new(true)
}

#[cfg(feature = "jdk-math")]
pub use activity_traversal::{ActivityConsumer, ActivityTraversal};
#[cfg(feature = "jdk-math")]
mod activity_traversal {
    use super::*;
    use crate::{
        assembly_region::AssemblyRegion,
        assembly_region_walker::{AssemblyRegionEvaluator, ShardTraversal},
        locus_iterator_by_state::LocusRead,
        pairhmm::jdk_math::JdkMath,
        read_pileup::ReadPileup,
        reference_confidence_model::ReferenceConfidenceModel,
        reference_context::ReferenceContext,
        reference_data_source::ReferenceDataSource,
        reference_file_source::ReferenceFileSource,
    };
    pub trait ActivityConsumer {
        fn forceCallingAllele(
            &mut self,
            _env: &mut JNIEnv,
            _locus: &SimpleInterval,
        ) -> HtsResult<bool> {
            Ok(false)
        }
        fn observe(
            &mut self,
            _env: &mut JNIEnv,
            _state: &ActivityProfileState,
            _pileup: &ReadPileup<LocusRead>,
        ) -> HtsResult<()> {
            Ok(())
        }
        fn apply(&mut self, env: &mut JNIEnv, region: AssemblyRegion) -> HtsResult<()>;
    }
    pub struct ActivityTraversal<'a> {
        pub traversal: ShardTraversal<'a>,
        pub minBaseQualityScore: i8,
        pub refModelDelQual: i8,
        pub activeRegionAltMultiplier: f64,
    }
    impl ActivityTraversal<'_> {
        pub fn traverse(
            &self,
            env: &mut JNIEnv,
            reference: &JObject,
            standardArgs: &StandardCallerArgumentCollection,
            consumer: &mut impl ActivityConsumer,
        ) -> HtsResult<()> {
            let vm = env.get_java_vm()?;
            let mut referenceSource = ReferenceFileSource::new(env, reference, false)?;
            let result = (|| {
                let ac = env.find_class("htsjdk/variant/variantcontext/Allele")?;
                let mut evaluator = Evaluator {
                    consumer,
                    reference: &mut referenceSource,
                    genotyper: initializeActiveRegionEvaluationGenotyperEngine(env, standardArgs)?,
                    model: ReferenceConfidenceModel::new(
                        JdkMath::new(&vm)?,
                        self.refModelDelQual,
                        false,
                    )
                    .map_err(|e| Failure(3, e.into()))?,
                    span: SpanningDeletionAlleles::new(env, &ac)?,
                    minBaseQualityScore: self.minBaseQualityScore,
                    activeRegionAltMultiplier: self.activeRegionAltMultiplier,
                };
                self.traversal.traverse(env, reference, &mut evaluator)
            })();
            result.and(referenceSource.close(env))
        }
    }
    struct Evaluator<'a, 'vm, C> {
        consumer: &'a mut C,
        reference: &'a mut ReferenceFileSource,
        genotyper: ActiveRegionEvaluationGenotyper,
        model: ReferenceConfidenceModel<'vm>,
        span: SpanningDeletionAlleles<'a>,
        minBaseQualityScore: i8,
        activeRegionAltMultiplier: f64,
    }
    impl<C: ActivityConsumer> AssemblyRegionEvaluator for Evaluator<'_, '_, C> {
        fn isActive(
            &mut self,
            env: &mut JNIEnv,
            locus: SimpleInterval,
            pileup: &ReadPileup<LocusRead>,
            single: Option<&str>,
        ) -> HtsResult<ActivityProfileState> {
            let state = if self.consumer.forceCallingAllele(env, &locus)? {
                ActivityProfileState::new(locus, 1.)?
            } else if pileup.elements().is_empty() {
                ActivityProfileState::new(locus, 0.)?
            } else {
                let base = ReferenceContext::new(Some(self.reference), Some(locus.clone()))
                    .getBase(env)? as u8;
                let mut math = ClusterMath::new(env)?;
                self.genotyper.isActive(
                    &mut math,
                    &mut self.model,
                    ActivityEvidence {
                        locus,
                        pileup: Some(ReadPileup::new(pileup.elements())),
                        assumedSingleSample: single,
                        forceCallingAllele: false,
                        referenceBase: base,
                        minBaseQualityScore: self.minBaseQualityScore,
                        activeRegionAltMultiplier: self.activeRegionAltMultiplier,
                    },
                    &self.span,
                )?
            };
            self.consumer.observe(env, &state, pileup)?;
            Ok(state)
        }
        fn apply(&mut self, env: &mut JNIEnv, region: AssemblyRegion) -> HtsResult<()> {
            self.consumer.apply(env, region)
        }
    }
}

/// Assembly stage of callRegion with no supplied alleles. The no-variation
/// caller handles inactive and empty regions without preparing assembly reads.
#[cfg(feature = "jdk-math")]
pub fn assembleActiveRegion(
    env: &mut jni::JNIEnv,
    region: crate::assembly_region::AssemblyRegion,
    args: &crate::assembly_based_caller_utils::AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    reference: &mut dyn crate::reference_data_source::ReferenceDataSource,
    assemblyEngine: &crate::read_threading_assembler::ReadThreadingAssembler,
    haplotypeToReferenceSWParameters: crate::smith_waterman::Parameters,
) -> crate::reference_types::HtsResult<Option<crate::assembly_result_set::AssemblyResultSet>> {
    if !region.isActive() || region.size() == 0 {
        return Ok(None);
    }
    crate::assembly_based_caller_utils::assembleReads(
        env,
        region,
        args,
        softClipLowQualityEnds,
        reference,
        assemblyEngine,
        haplotypeToReferenceSWParameters,
    )
    .map(Some)
}

#[cfg(feature = "jdk-math")]
pub use region_call::{callRegion, CallRegionStage, OrdinaryCallRegion, TrimmedAssembly};

#[cfg(feature = "jdk-math")]
mod region_call {
    use super::{HtsResult, JNIEnv};
    use crate::{
        assembly_based_caller_utils::{assembleReads, AssemblyReadArguments},
        assembly_region::AssemblyRegion,
        assembly_region_trimmer::{self, AssemblyRegionTrimmer},
        assembly_result_set::AssemblyResultSet,
        read_threading_assembler::ReadThreadingAssembler,
        reference_context::ReferenceContext,
        reference_data_source::ReferenceDataSource,
        reference_types::Failure,
        smith_waterman::Parameters,
    };
    use std::rc::Rc;

    /// Arguments of the ordinary sequence-graph branch only. Callers with
    /// feature inputs (given alleles or priors), sample or ploidy overrides,
    /// pileup detection, linked graphs, read error correction, flow collapse,
    /// or assembly debug output must use their respective entry points.
    /// The caller has already selected the default genotyping engine.
    pub struct OrdinaryCallRegion<'a> {
        pub justDetermineActiveRegions: bool,
        pub disableOptimizations: bool,
        pub maxMnpDistance: i32,
        pub reads: &'a AssemblyReadArguments,
        pub softClipLowQualityEnds: bool,
        pub assemblyEngine: &'a ReadThreadingAssembler,
        pub haplotypeToReferenceSWParameters: Parameters,
        pub trimmer: &'a AssemblyRegionTrimmer<'a>,
    }

    pub struct TrimmedAssembly {
        pub untrimmedAssemblyResult: AssemblyResultSet,
        pub trimmingResult: assembly_region_trimmer::Result,
        pub assemblyResult: AssemblyResultSet,
    }

    /// Continuations of callRegion. Neither the reference model nor genotyping
    /// has run at this boundary. In particular, an early return after trimming
    /// supplies an already finalized region to referenceModelForNoVariation.
    #[must_use]
    pub enum CallRegionStage {
        ActivityOnly,
        ReferenceModel {
            region: Rc<AssemblyRegion>,
            needsToBeFinalized: bool,
        },
        Trimmed(Box<TrimmedAssembly>),
    }

    /// HaplotypeCallerEngine.callRegion through AssemblyResultSet.trimTo.
    /// No VariantContext list or completed calls are produced here.
    pub fn callRegion(
        env: &mut JNIEnv,
        region: AssemblyRegion,
        hcArgs: &OrdinaryCallRegion<'_>,
        reference: &mut dyn ReferenceDataSource,
    ) -> HtsResult<CallRegionStage> {
        if hcArgs.justDetermineActiveRegions {
            return Ok(CallRegionStage::ActivityOnly);
        }
        // No supplied alleles in this mode, so an empty active region also exits.
        if !region.isActive() || region.size() == 0 {
            return Ok(CallRegionStage::ReferenceModel {
                region: Rc::new(region),
                needsToBeFinalized: true,
            });
        }
        let mut untrimmedAssemblyResult = assembleReads(
            env,
            region,
            hcArgs.reads,
            hcArgs.softClipLowQualityEnds,
            reference,
            hcArgs.assemblyEngine,
            hcArgs.haplotypeToReferenceSWParameters,
        )?;
        // With pileup detection disabled and no given alleles, the event set
        // already has the same comparator, order and membership as the trimmer input.
        let allVariationEvents =
            untrimmedAssemblyResult.getVariationEvents(env, hcArgs.maxMnpDistance)?;
        let region = untrimmedAssemblyResult
            .sharedRegionForGenotyping()
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IllegalStateException: missing assembly region".into(),
                )
            })?;
        let mut context =
            ReferenceContext::new(Some(reference), Some(region.getPaddedSpan().clone()));
        let trimmingResult =
            hcArgs
                .trimmer
                .trim(env, region.clone(), &allVariationEvents, &mut context)?;
        if !trimmingResult.isVariationPresent() && !hcArgs.disableOptimizations {
            return Ok(CallRegionStage::ReferenceModel {
                region,
                needsToBeFinalized: false,
            });
        }
        let variant = trimmingResult.getVariantRegion(env)?;
        let assemblyResult = untrimmedAssemblyResult.trimTo(env, Rc::new(variant))?;
        Ok(CallRegionStage::Trimmed(Box::new(TrimmedAssembly {
            untrimmedAssemblyResult,
            trimmingResult,
            assemblyResult,
        })))
    }
}

#[cfg(feature = "jdk-math")]
pub use genotyping_reads::{
    callRegionToLikelihoods, initializeSamples, GenotypingReadArguments, LikelihoodInputs,
    PreLikelihoodStage, DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
};

#[cfg(feature = "jdk-math")]
mod genotyping_reads {
    use super::{callRegion, CallRegionStage, OrdinaryCallRegion, TrimmedAssembly};
    use crate::{
        alignment_utils::unclippedReadLength,
        assembly_based_caller_utils::{splitReadsBySample, MINIMUM_READ_LENGTH_AFTER_TRIMMING},
        assembly_region::AssemblyRegion,
        indexed_sample_list::IndexedSampleList,
        instance_method::invoke,
        read_filter_library::mateOnSameContigOrNoMappedMate,
        reference_data_source::ReferenceDataSource,
        reference_types::{Failure, HtsResult},
        sam_record_read::{Methods, ReadData},
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::rc::Rc;

    pub const DEFAULT_READ_QUALITY_FILTER_THRESHOLD: i32 = 20;
    const READ_LENGTH_FILTER_THRESHOLD: i32 = 10;

    /// Sample order for ordinary HC without sample-name selection.
    pub fn initializeSamples(
        env: &mut JNIEnv,
        readsHeader: &JObject,
    ) -> HtsResult<IndexedSampleList> {
        let names = env.with_local_frame(12, |env| {
            crate::read_utils::sampleNamesFromHeader(env, readsHeader)
        })?;
        let list = names
            .iter()
            .map(|name| Some(name.encode_utf16().collect()))
            .collect::<Vec<_>>();
        IndexedSampleList::fromCollection(Some(&list)).map_err(|e| Failure(3, format!("{e:?}")))
    }

    pub struct GenotypingReadArguments<'a> {
        pub mappingQualityThreshold: i32,
        pub keepRG: Option<&'a str>,
        pub dontGenotype: bool,
    }
    impl Default for GenotypingReadArguments<'_> {
        fn default() -> Self {
            Self {
                mappingQualityThreshold: DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
                keepRG: None,
                dontGenotype: false,
            }
        }
    }

    pub struct LikelihoodInputs {
        pub assembly: Box<TrimmedAssembly>,
        pub samplesList: Rc<IndexedSampleList>,
        pub reads: Vec<Vec<GlobalRef>>,
        pub perSampleFilteredReadList: Vec<Vec<GlobalRef>>,
    }

    /// No likelihoods have been evaluated yet. A filtered-out region returns
    /// its original finalized reads, not the trimmed working copy.
    #[must_use]
    pub enum PreLikelihoodStage {
        ActivityOnly,
        ReferenceModel {
            region: Rc<AssemblyRegion>,
            needsToBeFinalized: bool,
        },
        DontGenotype,
        Ready(LikelihoodInputs),
    }

    fn removeReadStubs(
        env: &mut JNIEnv,
        methods: &Methods,
        region: &mut AssemblyRegion,
    ) -> HtsResult<()> {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let stubs = env.new_object("java/util/ArrayList", "()V", &[])?;
            let mut any = false;
            for r in region.getReads() {
                let length = env.with_local_frame(12, |env| -> HtsResult<i32> {
                    let obj = env.new_local_ref(&r)?;
                    unclippedReadLength(&mut ReadData::new(env, methods, obj)?)
                })?;
                if length < MINIMUM_READ_LENGTH_AFTER_TRIMMING {
                    invoke!(
                        env,
                        &stubs,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[r.as_obj().into()]
                    )?;
                    any = true;
                }
            }
            if any {
                region.removeAll(env, &stubs)?;
            }
            Ok(())
        })
    }

    fn filterNonPassingReads(
        env: &mut JNIEnv,
        methods: &Methods,
        activeRegion: &mut AssemblyRegion,
        args: &GenotypingReadArguments,
        minimumLength: i32,
    ) -> HtsResult<Vec<GlobalRef>> {
        const MISSING_RG: &str = "java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getReadGroup()\" is null";
        env.with_local_frame(12, |env| -> HtsResult<_> {
            let keep = args.keepRG.map(|s| env.new_string(s)).transpose()?;
            let rejected = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
            let mut filtered = vec![];
            for r in activeRegion.getReads() {
                let reject = env.with_local_frame(20, |env| -> HtsResult<bool> {
                    let obj = env.new_local_ref(&r)?;
                    let mut rec = ReadData::new(env, methods, obj)?;
                    // Do not decode the CIGAR a second time when stub removal has
                    // already established the same (or stronger) lower bound.
                    if (minimumLength < READ_LENGTH_FILTER_THRESHOLD
                        && unclippedReadLength(&mut rec)? < READ_LENGTH_FILTER_THRESHOLD)
                        || i32::from(rec.getMappingQuality()?) < args.mappingQualityThreshold
                        || !mateOnSameContigOrNoMappedMate(&mut rec)?
                    {
                        return Ok(true);
                    }
                    if let Some(group) = &keep {
                        if !rec.hasReadGroup()? {
                            return Err(Failure(3, MISSING_RG.into()));
                        }
                        return Ok(!rec.same_read_group(group)?);
                    }
                    Ok(false)
                })?;
                if reject
                    && invoke!(
                        env,
                        &rejected,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[r.as_obj().into()]
                    )?
                    .z()?
                {
                    filtered.push(r)
                }
            }
            if !filtered.is_empty() {
                activeRegion.removeAll(env, &rejected)?;
            }
            Ok(filtered)
        })
    }

    /// Continue callRegion up to computeReadLikelihoods. Supplied alleles and
    /// pileup events are empty in this branch, so none change the assembly.
    pub fn callRegionToLikelihoods(
        env: &mut JNIEnv,
        region: AssemblyRegion,
        hcArgs: &OrdinaryCallRegion<'_>,
        reference: &mut dyn ReferenceDataSource,
        samplesList: &Rc<IndexedSampleList>,
        args: &GenotypingReadArguments,
    ) -> HtsResult<PreLikelihoodStage> {
        let mut assembly = match callRegion(env, region, hcArgs, reference)? {
            CallRegionStage::ActivityOnly => return Ok(PreLikelihoodStage::ActivityOnly),
            CallRegionStage::ReferenceModel {
                region,
                needsToBeFinalized,
            } => {
                return Ok(PreLikelihoodStage::ReferenceModel {
                    region,
                    needsToBeFinalized,
                })
            }
            CallRegionStage::Trimmed(a) => a,
        };
        let original = assembly
            .untrimmedAssemblyResult
            .sharedRegionForGenotyping()
            .ok_or_else(|| Failure(3, "missing assembly region".into()))?;
        let readsHeader = original.getHeader();
        let methods = env.with_local_frame(48, Methods::new)?;
        let regionForGenotyping = assembly.assemblyResult.getRegionForGenotypingMut()?;
        removeReadStubs(env, &methods, regionForGenotyping)?;
        let filteredReads = filterNonPassingReads(
            env,
            &methods,
            regionForGenotyping,
            args,
            MINIMUM_READ_LENGTH_AFTER_TRIMMING,
        )?;
        let perSampleFilteredReadList = splitReadsBySample(
            env,
            &methods,
            samplesList.as_ref(),
            readsHeader,
            filteredReads,
        )?;
        if !assembly.assemblyResult.isVariationPresent() && !hcArgs.disableOptimizations {
            return Ok(PreLikelihoodStage::ReferenceModel {
                region: original,
                needsToBeFinalized: false,
            });
        }
        if args.dontGenotype {
            return Ok(PreLikelihoodStage::DontGenotype);
        }
        let regionForGenotyping = assembly
            .assemblyResult
            .getRegionForGenotyping()
            .expect("trimmed assembly region");
        if regionForGenotyping.size() == 0 && !hcArgs.disableOptimizations {
            return Ok(PreLikelihoodStage::ReferenceModel {
                region: original,
                needsToBeFinalized: false,
            });
        }
        let reads = splitReadsBySample(
            env,
            &methods,
            samplesList.as_ref(),
            readsHeader,
            regionForGenotyping.getReads(),
        )?;
        Ok(PreLikelihoodStage::Ready(LikelihoodInputs {
            assembly,
            samplesList: samplesList.clone(),
            reads,
            perSampleFilteredReadList,
        }))
    }
}

#[cfg(feature = "jdk-math")]
impl LikelihoodInputs {
    /// Ordinary, non-flow callRegion at the likelihood boundary. Sample-local
    /// evidence indices refer to self.reads, even after disqualification.
    /// This step neither subsets haplotypes nor calls genotypes.
    pub fn computeReadLikelihoods(
        &self,
        env: &mut JNIEnv,
        engine: &crate::pairhmm_likelihood_calculation_engine::OrdinaryPairHMM,
    ) -> HtsResult<Vec<crate::allele_likelihoods::SampleEvidenceLikelihoods>> {
        let assembly = &self.assembly.assemblyResult;
        if assembly.isPartiallyDeterminedList() {
            return Err(crate::reference_types::Failure(
                3,
                "Partially determined haplotypes require the PDHMM engine".into(),
            ));
        }
        let haplotypes = assembly
            .getHaplotypeList()
            .iter()
            .map(|h| h.borrow())
            .collect::<Vec<_>>();
        let alleles = haplotypes
            .iter()
            .map(|h| (h.getBases(), h.isReference()))
            .collect::<Vec<_>>();
        engine.computeReadLikelihoods(env, &self.reads, &alleles)
    }
}

#[cfg(feature = "jdk-math")]
impl LikelihoodInputs {
    /// Ordinary callRegion after PairHMM. No stepwise rescoring, haplotype
    /// filtering or PDHMM. Matrix indices continue to address the returned rows.
    pub fn realignReadsToTheirBestHaplotype(
        &self,
        env: &mut JNIEnv,
        likelihoods: &[crate::allele_likelihoods::SampleEvidenceLikelihoods],
        aligner: &mut crate::smith_waterman_aligner::SmithWatermanAligner,
        parameters: crate::smith_waterman::Parameters,
    ) -> HtsResult<Vec<Vec<jni::objects::GlobalRef>>> {
        let assembly = &self.assembly.assemblyResult;
        if assembly.isPartiallyDeterminedList() {
            return Err(crate::reference_types::Failure(
                3,
                "Ordinary read realignment does not support PDHMM".into(),
            ));
        }
        let map = crate::assembly_based_caller_utils::realignReadsToTheirBestHaplotype(
            env,
            assembly,
            &self.reads,
            likelihoods,
            aligner,
            parameters,
        )?;
        map.changeEvidence(env, &self.reads, likelihoods)
    }
}
