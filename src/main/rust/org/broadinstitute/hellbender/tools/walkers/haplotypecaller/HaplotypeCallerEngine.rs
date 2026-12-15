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
        fn onTraversalStart(&mut self, _env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
            Ok(())
        }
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
            let genotyper = initializeActiveRegionEvaluationGenotyperEngine(env, standardArgs)?;
            self.traversal.withReads(env,reference,|env,engine,header|{
                self.traverseWithGenotyper(env,reference,engine,header,genotyper,consumer)
            })
        }

        pub(crate) fn traverseWithGenotyper<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            reference: &JObject,
            engine: &crate::gatk_tool::GATKTool<'j>,
            header: &JObject,
            genotyper: ActiveRegionEvaluationGenotyper,
            consumer: &mut impl ActivityConsumer,
        ) -> HtsResult<()> {
            let vm = env.get_java_vm()?;
            let mut referenceSource = ReferenceFileSource::new(env, reference, false)?;
            let result = (|| {
                let ac = env.find_class("htsjdk/variant/variantcontext/Allele")?;
                let mut evaluator = Evaluator {
                    consumer,
                    reference: &mut referenceSource,
                    genotyper,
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
                self.traversal.traverseReads(env,engine,header,&mut evaluator)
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
        fn onTraversalStart(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
            self.consumer.onTraversalStart(env, header)
        }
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
        sampleListFromNames(&names)
    }

    pub(super) fn sampleListFromNames(names: &[String]) -> HtsResult<IndexedSampleList> {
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

    pub(super) fn filterNonPassingReads(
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

#[cfg(feature = "jdk-math")]
pub use reference_calls::{callRegionWithReferenceConfidence, containsCalls};

#[cfg(feature = "jdk-math")]
mod reference_calls {
    use super::{invoke, HtsResult, JNIEnv};
    use crate::{assembly_region::AssemblyRegion, assembly_region_trimmer};
    use jni::objects::JObject;

    /// Input is CalledHaplotypes.getCalls(). Stop on the first called genotype,
    /// including a called reference genotype. A nonempty list alone is insufficient.
    pub fn containsCalls(env: &mut JNIEnv, calls: &JObject) -> HtsResult<bool> {
        env.with_local_frame(16, |env| {
            let variants = invoke!(env, calls, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &variants, "hasNext", "()Z", &[])?.z()? {
                let vc = invoke!(env, &variants, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let vc = env.auto_local(vc);
                let genotypes = invoke!(
                    env,
                    &vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[]
                )?
                .l()?;
                let genotypes = env.auto_local(genotypes);
                let it =
                    invoke!(env, &genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
                let it = env.auto_local(it);
                while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                    let genotype = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    let genotype = env.auto_local(genotype);
                    if invoke!(env, &genotype, "isCalled", "()Z", &[])?.z()? {
                        return Ok(true);
                    }
                }
            }
            Ok(false)
        })
    }

    /// The emitReferenceConfidence branch of callRegion after genotyping.
    /// Both model calls are lazy. In particular the right flank is trimmed
    /// only after the central calculation and its addAll have succeeded.
    pub fn callRegionWithReferenceConfidence<'j>(
        env: &mut JNIEnv<'j>,
        trimmingResult: &assembly_region_trimmer::Result,
        calls: &JObject,
        mut referenceModelForNoVariation: impl FnMut(
            &mut JNIEnv<'j>,
            &AssemblyRegion,
            bool,
        ) -> HtsResult<JObject<'j>>,
        calculateRefConfidence: impl FnOnce(&mut JNIEnv<'j>, &JObject) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        if !containsCalls(env, calls)? {
            return referenceModelForNoVariation(env, trimmingResult.originalRegion(), false);
        }
        collectReferenceConfidence(
            env,
            trimmingResult,
            &mut (),
            |_, env, region| referenceModelForNoVariation(env, &region, false),
            |_, env| calculateRefConfidence(env, calls),
        )
    }

    pub(super) fn collectReferenceConfidence<'j, S>(
        env: &mut JNIEnv<'j>,
        trimmingResult: &assembly_region_trimmer::Result,
        state: &mut S,
        mut flank: impl FnMut(
            &mut S,
            &mut JNIEnv<'j>,
            std::rc::Rc<AssemblyRegion>,
        ) -> HtsResult<JObject<'j>>,
        central: impl FnOnce(&mut S, &mut JNIEnv<'j>) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        let result = env.new_object("java/util/LinkedList", "()V", &[])?;
        let append = |env: &mut JNIEnv<'j>, part: JObject<'j>| -> HtsResult<()> {
            let part = env.auto_local(part);
            invoke!(
                env,
                &result,
                "addAll",
                "(Ljava/util/Collection;)Z",
                &[(&*part).into()]
            )?;
            Ok(())
        };
        if let Some(left) = trimmingResult.nonVariantLeftFlankRegion(env)? {
            let part = flank(state, env, left)?;
            append(env, part)?;
        }
        let central = central(state, env)?;
        append(env, central)?;
        if let Some(right) = trimmingResult.nonVariantRightFlankRegion(env)? {
            let part = flank(state, env, right)?;
            append(env, part)?;
        }
        Ok(result)
    }
}

/// Non-ERC return of callRegion. The input is CalledHaplotypes.getCalls().
/// Collectors.toList creates a fresh list even when all contexts are unchanged.
#[cfg(feature = "jdk-math")]
pub fn callRegionWithoutReferenceConfidence<'j>(
    env: &mut JNIEnv<'j>,
    calls: &jni::objects::JObject,
) -> HtsResult<jni::objects::JObject<'j>> {
    env.with_local_frame_returning_local(12, |env| {
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        let it = invoke!(env, calls, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let vc = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let vc = env.auto_local(vc);
            let updated = crate::rms_mapping_quality::finalizeRawMQ(env, &vc)?;
            let updated = env.auto_local(updated);
            invoke!(
                env,
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*updated).into()]
            )?;
        }
        Ok(result)
    })
}

#[cfg(feature = "jdk-math")]
pub use no_variation::{referenceModelForNoVariation, NoVariationArguments, ReferenceModelInputs};

#[cfg(feature = "jdk-math")]
mod no_variation {
    use super::{
        genotyping_reads::filterNonPassingReads, GenotypingReadArguments, HtsResult, JNIEnv,
        SimpleInterval,
    };
    use crate::{
        assembly_based_caller_utils::{
            createDummyStratifiedReadMap, createReferenceHaplotype,
            finalizeRegionForReferenceModel, AssemblyReadArguments, DummyStratifiedReadMap,
        },
        assembly_region::AssemblyRegion,
        assembly_result::SharedHaplotype,
        indexed_sample_list::IndexedSampleList,
        ploidy_model::PloidyModel,
        reference_data_source::ReferenceDataSource,
        sam_record_read::Methods,
    };
    use jni::objects::JObject;
    use std::{cell::RefCell, rc::Rc};

    pub struct NoVariationArguments<'a> {
        pub emitReferenceConfidence: bool,
        pub reads: &'a AssemblyReadArguments,
        pub softClipLowQualityEnds: bool,
        pub errorCorrectReads: bool,
        pub usePileupDetection: bool,
        pub genotyping: &'a GenotypingReadArguments<'a>,
        pub samplesList: &'a IndexedSampleList,
        pub supportVariants: bool,
    }

    /// Exact arguments at the call to ReferenceConfidenceModel.calculateRefConfidence.
    pub struct ReferenceModelInputs<'a> {
        pub refHaplotype: &'a SharedHaplotype,
        pub calledHaplotypes: &'a [SharedHaplotype],
        pub paddedReferenceLoc: &'a SimpleInterval,
        pub activeRegion: &'a AssemblyRegion,
        pub readLikelihoods: DummyStratifiedReadMap<'a>,
        pub ploidyModel: &'a dyn PloidyModel,
        pub calls: &'a JObject<'a>,
        pub applyPriors: bool,
        pub priors: &'a JObject<'a>,
    }

    impl ReferenceModelInputs<'_> {
        pub fn calculateRefConfidence<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            model: &mut crate::reference_confidence_model::ReferenceConfidenceModel<'_>,
            indelInformativeDepthIndelSize: i32,
            useSoftClippedBases: bool,
            numRefSamplesForPrior: i32,
        ) -> HtsResult<JObject<'j>> {
            use crate::reference_confidence_model::ReferenceConfidenceRegion;
            let likelihoods = &self.readLikelihoods;
            let reference = self.refHaplotype.borrow();
            let region = ReferenceConfidenceRegion {
                refHaplotype: &reference,
                calledHaplotypes: self.calledHaplotypes,
                paddedReferenceLoc: self.paddedReferenceLoc,
                activeRegion: self.activeRegion,
                samples: likelihoods.samplesList,
                sampleEvidence: likelihoods.likelihoods.first().map(|m| m.evidence()).unwrap_or_default(),
                records: likelihoods.reads.first().map(Vec::as_slice).unwrap_or_default(),
                ploidyModel: self.ploidyModel,
                variantCalls: self.calls,
                indelInformativeDepthIndelSize,
                useSoftClippedBases,
            };
            model.calculateRefConfidenceWithPriors(
                env, region, self.applyPriors, Some(self.priors), numRefSamplesForPrior,
            )
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn referenceModelForNoVariation<'j, 'p>(
        env: &mut JNIEnv<'j>,
        region: &mut AssemblyRegion,
        needsToBeFinalized: bool,
        priors: &JObject,
        args: &NoVariationArguments,
        referenceReader: &mut dyn ReferenceDataSource,
        getLocalGenotypingEngine: impl FnOnce(&AssemblyRegion) -> HtsResult<&'p dyn PloidyModel>,
        calculateRefConfidence: impl FnOnce(
            &mut JNIEnv<'j>,
            ReferenceModelInputs<'_>,
        ) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        let ploidyModel = getLocalGenotypingEngine(region)?;
        let empty = |env: &mut JNIEnv<'j>| -> HtsResult<JObject<'j>> {
            Ok(env
                .call_static_method(
                    "java/util/Collections",
                    "emptyList",
                    "()Ljava/util/List;",
                    &[],
                )?
                .l()?)
        };
        if !args.emitReferenceConfidence {
            return empty(env);
        }
        if needsToBeFinalized {
            finalizeRegionForReferenceModel(
                env,
                region,
                args.reads,
                args.softClipLowQualityEnds,
                args.errorCorrectReads,
                args.usePileupDetection,
            )?;
        }
        let methods = env.with_local_frame(48, Methods::new)?;
        // The reference path did not remove read stubs during genotyping.
        filterNonPassingReads(env, &methods, region, args.genotyping, 0)?;
        let paddedReferenceLoc = region.getPaddedSpan();
        let refHaplotype = Rc::new(RefCell::new(createReferenceHaplotype(
            env,
            region,
            paddedReferenceLoc,
            referenceReader,
        )?));
        let readLikelihoods = createDummyStratifiedReadMap(
            env,
            &methods,
            &refHaplotype,
            args.samplesList,
            region.getHeader(),
            region,
        )?;
        let calls = empty(env)?;
        let calls = env.auto_local(calls);
        calculateRefConfidence(
            env,
            ReferenceModelInputs {
                refHaplotype: &refHaplotype,
                calledHaplotypes: std::slice::from_ref(&refHaplotype),
                paddedReferenceLoc,
                activeRegion: region,
                readLikelihoods,
                ploidyModel,
                calls: &calls,
                applyPriors: args.supportVariants,
                priors,
            },
        )
    }
}

#[cfg(feature = "jdk-math")]
pub use sample_selection::{removeReadsFromAllSamplesExcept, SampleSelection};

#[cfg(feature = "jdk-math")]
mod sample_selection {
    use super::{
        GenotypingReadArguments, HtsResult, JNIEnv, OrdinaryCallRegion, PreLikelihoodStage,
    };
    use crate::{
        assembly_region::AssemblyRegion,
        indexed_sample_list::IndexedSampleList,
        instance_method::invoke,
        java_stack_trace::Site,
        read_utils,
        reference_data_source::ReferenceDataSource,
        reference_types::Failure,
        sam_record_read::{Methods, ReadData},
        sample_list::{SampleList, SampleName},
    };
    use jni::objects::{GlobalRef, JObject};
    use std::rc::Rc;

    /// initializeSamples keeps the same names in sampleSet and samplesList.
    /// Use a single ordered representation, also for singleton selection.
    pub struct SampleSelection {
        pub samplesList: Rc<IndexedSampleList>,
        pub sampleNameToUse: Option<GlobalRef>,
    }

    impl SampleSelection {
        pub fn initializeSamples(
            env: &mut JNIEnv,
            readsHeader: &JObject,
            sampleNameToUse: Option<&str>,
        ) -> HtsResult<Self> {
            env.with_local_frame(16, |env| {
                Self::initializeSamplesWithSet(env, readsHeader, sampleNameToUse).map(|(s, _)| s)
            })
        }

        pub(crate) fn initializeSamplesWithSet<'j>(
            env: &mut JNIEnv<'j>,
            readsHeader: &JObject,
            sampleNameToUse: Option<&str>,
        ) -> HtsResult<(Self, JObject<'j>)> {
            let sampleSet = read_utils::sampleSetFromHeader(env, readsHeader)?;
            let names = read_utils::sampleNamesFromSet(env, &sampleSet)?;
            let mut samples = super::genotyping_reads::sampleListFromNames(&names)?;
            let mut target = None;
            if let Some(name) = sampleNameToUse {
                let units: SampleName = name.encode_utf16().collect();
                if samples
                    .indexOfSample(Some(&units))
                    .map_err(|e| Failure(3, format!("{e:?}")))?
                    < 0
                {
                    let message = concat!(
                        "Argument --sample_name has a bad value: ",
                        "Specified name does not exist in input bam files"
                    );
                    let site=Site::new(
                        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
                        "initializeSamples","HaplotypeCallerEngine.java",422,
                    );
                    return Err(Failure(1,message.into()).with_java_trace(
                        "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
                        &[site],
                    ));
                }
                if samples.numberOfSamples() != 1 {
                    samples = IndexedSampleList::fromArray(Some(&[Some(units)]))
                        .map_err(|e| Failure(3, format!("{e:?}")))?;
                    let selected = env.new_string(name)?;
                    let selected = env.auto_local(selected);
                    invoke!(env, &sampleSet, "clear", "()V", &[])?;
                    invoke!(env, &sampleSet, "add", "(Ljava/lang/Object;)Z", &[(&*selected).into()])?;
                    target = Some(env.new_global_ref(&selected)?);
                }
            }
            Ok((Self {
                samplesList: Rc::new(samples),
                sampleNameToUse: target,
            }, sampleSet))
        }

        /// The activity-only return precedes sample removal. Inactive regions
        /// and regions made empty by selection must still use the reference model.
        pub fn selectRegionReads(
            &self,
            env: &mut JNIEnv,
            region: &mut AssemblyRegion,
            justDetermineActiveRegions: bool,
        ) -> HtsResult<()> {
            if !justDetermineActiveRegions {
                if let Some(target) = &self.sampleNameToUse {
                    removeReadsFromAllSamplesExcept(env, target.as_obj(), region)?;
                }
            }
            Ok(())
        }

        /// The ordinary callRegion path does not take given alleles or priors.
        pub fn callRegionToLikelihoods(
            &self,
            env: &mut JNIEnv,
            mut region: AssemblyRegion,
            hcArgs: &OrdinaryCallRegion,
            reference: &mut dyn ReferenceDataSource,
            args: &GenotypingReadArguments,
        ) -> HtsResult<PreLikelihoodStage> {
            self.selectRegionReads(env, &mut region, hcArgs.justDetermineActiveRegions)?;
            super::callRegionToLikelihoods(env, region, hcArgs, reference, &self.samplesList, args)
        }
    }

    pub fn removeReadsFromAllSamplesExcept(
        env: &mut JNIEnv,
        targetSample: &JObject,
        region: &mut AssemblyRegion,
    ) -> HtsResult<()> {
        const NO_SAMPLE: &str = concat!(
            "Cannot invoke \"String.equals(Object)\" because the return value of ",
            "\"org.broadinstitute.hellbender.utils.read.ReadUtils.getSampleName(",
            "org.broadinstitute.hellbender.utils.read.GATKRead, ",
            "htsjdk.samtools.SAMFileHeader)\" is null"
        );
        env.with_local_frame(48, |env| {
            let rejected = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
            let methods = Methods::new(env)?;
            for read in region.getReads() {
                env.with_local_frame(12, |env| -> HtsResult<()> {
                    let obj = env.new_local_ref(&read)?;
                    let mut data = ReadData::new(env, &methods, obj)?;
                    let group = read_utils::getSAMReadGroupRecord(&mut data, region.getHeader())?;
                    let sample = if group.is_null() {
                        JObject::null()
                    } else {
                        invoke!(env, &group, "getSample", "()Ljava/lang/String;", &[])?.l()?
                    };
                    if sample.is_null() {
                        return crate::annotation_trace::null_error(env, NO_SAMPLE)
                            .map_err(Into::into);
                    }
                    if !invoke!(
                        env,
                        &sample,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[targetSample.into()]
                    )?
                    .z()?
                    {
                        invoke!(
                            env,
                            &rejected,
                            "add",
                            "(Ljava/lang/Object;)Z",
                            &[read.as_obj().into()]
                        )?;
                    }
                    Ok(())
                })?;
            }
            region.removeAll(env, &rejected)
        })
    }
}

#[cfg(feature = "jdk-math")]
pub use ordinary_calls::{OrdinaryGenotyping, ReferenceConfidenceOutput};

#[cfg(feature = "jdk-math")]
mod ordinary_calls {
    use super::{
        callRegionWithoutReferenceConfidence, containsCalls, referenceModelForNoVariation,
        reference_calls, GenotypingReadArguments, NoVariationArguments, OrdinaryCallRegion,
        PreLikelihoodStage, SampleSelection,
    };
    use crate::{
        allele_likelihoods::SampleEvidenceBatch,
        assembly_region::AssemblyRegion,
        genotyping_data::sampleError,
        haplotype_caller_genotyping_engine::{
            self as hc, GenotypingOptions, GenotypingRegion, HaplotypeCallerGenotypingEngine,
        },
        homogeneous_ploidy_model::HomogeneousPloidyModel,
        independent_sample_genotypes_model::IndependentSampleGenotypesModel,
        mann_whitney_u::MannWhitneyU,
        pairhmm_likelihood_calculation_engine::OrdinaryPairHMM,
        reference_confidence_model::{ReferenceConfidenceModel, ReferenceConfidenceRegion},
        reference_data_source::ReferenceDataSource,
        reference_types::{Failure, HtsResult},
        sample_list::SampleList,
        smith_waterman::Parameters,
        smith_waterman_aligner::SmithWatermanAligner,
        standard_caller_argument_collection::StandardCallerArgumentCollection,
        variant_annotator_engine::VariantAnnotatorEngine,
    };
    use jni::{objects::JObject, JNIEnv};
    use std::rc::Rc;

    pub struct ReferenceConfidenceOutput<'a, 'vm> {
        pub model: &'a mut ReferenceConfidenceModel<'vm>,
        pub indelInformativeDepthIndelSize: i32,
        pub useSoftClippedBases: bool,
        pub numRefSamplesForPrior: i32,
    }

    /// Ordinary assembly, PairHMM and independent-sample genotyping. The caller
    /// chooses the sample set and local genotyper before entering each region.
    /// Given alleles, stepwise or allele filtering, PDHMM, flow, pileup detection,
    /// read correction and BAM output use other branches of the Java method.
    pub struct OrdinaryGenotyping<'a, 'vm, 'cfg> {
        pub standardArgs: &'a mut StandardCallerArgumentCollection<'cfg>,
        pub localGenotypingEngine: &'a mut HaplotypeCallerGenotypingEngine,
        pub genotypingModel: &'a IndependentSampleGenotypesModel<'a, 'vm>,
        pub options: GenotypingOptions<'a>,
        pub likelihoodCalculationEngine: OrdinaryPairHMM<'vm>,
        pub aligner: &'a mut SmithWatermanAligner,
        pub readToHaplotypeSWParameters: Parameters,
        pub annotationEngine: &'a mut VariantAnnotatorEngine,
        pub rankSum: &'a MannWhitneyU,
        pub referenceConfidence: Option<ReferenceConfidenceOutput<'a, 'vm>>,
    }

    fn noCalls<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "emptyList",
                "()Ljava/util/List;",
                &[],
            )?
            .l()?)
    }

    impl OrdinaryGenotyping<'_, '_, '_> {
        pub fn shutdown(self, env: &mut JNIEnv, reference: &dyn ReferenceDataSource) -> HtsResult<()> {
            self.likelihoodCalculationEngine.close(env)?;
            self.aligner.close(env).map_err(|e| Failure(3, e.to_string()))?;
            reference.close(env)
        }

        /// VCpriors is None when no support source was configured. A configured
        /// source with zero local records still applies the posterior model.
        #[allow(clippy::too_many_arguments)]
        pub fn callRegion<'j>(
            &mut self,
            env: &mut JNIEnv<'j>,
            region: AssemblyRegion,
            hcArgs: &OrdinaryCallRegion,
            genotyping: &GenotypingReadArguments,
            reference: &mut dyn ReferenceDataSource,
            selection: &SampleSelection,
            VCpriors: Option<&JObject>,
        ) -> HtsResult<JObject<'j>> {
            let stage =
                selection.callRegionToLikelihoods(env, region, hcArgs, reference, genotyping)?;
            let samples = selection.samplesList.as_ref();
            let ploidy = HomogeneousPloidyModel::new(
                Some(samples),
                self.standardArgs.genotypeArgs.samplePloidy,
            )
            .map_err(sampleError)?;
            let noVariation = NoVariationArguments {
                emitReferenceConfidence: self.referenceConfidence.is_some(),
                reads: hcArgs.reads,
                softClipLowQualityEnds: hcArgs.softClipLowQualityEnds,
                errorCorrectReads: false,
                usePileupDetection: false,
                genotyping,
                samplesList: samples,
                supportVariants: VCpriors.is_some(),
            };
            let mut flank = |output: &mut ReferenceConfidenceOutput,
                             env: &mut JNIEnv<'j>,
                             region: Rc<AssemblyRegion>,
                             needs: bool|
             -> HtsResult<JObject<'j>> {
                let mut region = Rc::try_unwrap(region)
                    .map_err(|_| Failure(3, "shared reference region after assembly".into()))?;
                let empty;
                let priors = if let Some(v) = VCpriors {
                    v
                } else {
                    let list = noCalls(env)?;
                    empty = env.auto_local(list);
                    empty.as_ref()
                };
                referenceModelForNoVariation(
                    env,
                    &mut region,
                    needs,
                    priors,
                    &noVariation,
                    reference,
                    |_| Ok(&ploidy),
                    |env, input| {
                        input.calculateRefConfidence(
                            env,
                            output.model,
                            output.indelInformativeDepthIndelSize,
                            output.useSoftClippedBases,
                            output.numRefSamplesForPrior,
                        )
                    },
                )
            };
            let mut data = match stage {
                PreLikelihoodStage::ActivityOnly | PreLikelihoodStage::DontGenotype => {
                    return noCalls(env)
                }
                PreLikelihoodStage::ReferenceModel {
                    region,
                    needsToBeFinalized,
                } => {
                    return match self.referenceConfidence.as_mut() {
                        None => noCalls(env),
                        Some(out) => flank(out, env, region, needsToBeFinalized),
                    }
                }
                PreLikelihoodStage::Ready(data) => data,
            };
            let mut readLikelihoods =
                data.computeReadLikelihoods(env, &self.likelihoodCalculationEngine)?;
            let mut reads = data.realignReadsToTheirBestHaplotype(
                env,
                &readLikelihoods,
                self.aligner,
                self.readToHaplotypeSWParameters,
            )?;
            // Matrix indices must keep addressing the same records after realignment.
            // Append early-filtered records only for annotation, never as HMM evidence.
            if reads.len() != data.perSampleFilteredReadList.len() {
                return Err(Failure(3, "missing per-sample filtered read list".into()));
            }
            let mut filtered = Vec::with_capacity(reads.len());
            for (s, (pool, extra)) in reads
                .iter_mut()
                .zip(&mut data.perSampleFilteredReadList)
                .enumerate()
            {
                let offset = pool.len();
                pool.append(extra);
                filtered.push(SampleEvidenceBatch {
                    name: samples.getSample(s as i32).map_err(sampleError)?.into(),
                    reads: pool.as_slice(),
                    ids: (offset..pool.len()).collect(),
                });
            }
            let pools = filtered.iter().map(|batch| batch.reads).collect::<Vec<_>>();
            let assembly = &data.assembly.assemblyResult;
            let activeRegion = assembly
                .getRegionForGenotyping()
                .ok_or_else(|| Failure(3, "missing genotyping region".into()))?;
            let paddedReferenceLoc = assembly
                .getPaddedReferenceLoc()
                .ok_or_else(|| Failure(3, "missing padded reference interval".into()))?;
            let input = GenotypingRegion {
                haplotypes: assembly.getHaplotypeList(),
                samples,
                readLikelihoods: &mut readLikelihoods,
                readsBySample: &pools,
                naturalLog: false,
                perSampleFilteredReadList: &filtered,
                reference: assembly
                    .getFullReferenceWithPadding()
                    .ok_or_else(|| Failure(3, "missing padded reference".into()))?,
                refLoc: paddedReferenceLoc,
                activeRegionWindow: activeRegion.getSpan(),
                givenAlleles: &[],
                emitReferenceConfidence: self.referenceConfidence.is_some(),
                maxMnpDistance: hcArgs.maxMnpDistance,
                header: activeRegion.getHeader(),
                withBamOut: false,
                suspiciousLocations: &Default::default(),
            };
            let called = self.localGenotypingEngine.assignGenotypeLikelihoods(
                env,
                self.standardArgs,
                self.genotypingModel,
                &self.options,
                input,
                |env, vc, _, likelihoods| {
                    hc::annotateContext(
                        env,
                        vc,
                        self.annotationEngine,
                        likelihoods,
                        samples,
                        &pools,
                        self.rankSum,
                    )
                },
            )?;
            let calls = called.getCalls();
            let Some(output) = self.referenceConfidence.as_mut() else {
                return callRegionWithoutReferenceConfidence(env, calls);
            };
            if !containsCalls(env, calls)? {
                // Release both assembly owners before filtering the original region.
                let original = data
                    .assembly
                    .untrimmedAssemblyResult
                    .sharedRegionForGenotyping()
                    .ok_or_else(|| Failure(3, "missing original assembly region".into()))?;
                drop(data);
                return flank(output, env, original, false);
            }
            reference_calls::collectReferenceConfidence(
                env,
                &data.assembly.trimmingResult,
                output,
                |out, env, region| flank(out, env, region, false),
                |out, env| {
                    let haplotype = assembly
                        .getReferenceHaplotype()
                        .ok_or_else(|| Failure(3, "missing reference haplotype".into()))?
                        .borrow();
                    let calledHaplotypes = called.getCalledHaplotypes().borrow();
                    let input = ReferenceConfidenceRegion {
                        refHaplotype: &haplotype,
                        calledHaplotypes: &*calledHaplotypes,
                        paddedReferenceLoc,
                        activeRegion,
                        samples,
                        sampleEvidence: readLikelihoods
                            .first()
                            .map(|s| s.evidence())
                            .unwrap_or_default(),
                        records: pools.first().copied().unwrap_or_default(),
                        ploidyModel: &ploidy,
                        variantCalls: calls,
                        indelInformativeDepthIndelSize: out.indelInformativeDepthIndelSize,
                        useSoftClippedBases: out.useSoftClippedBases,
                    };
                    out.model.calculateRefConfidenceWithPriors(
                        env,
                        input,
                        VCpriors.is_some(),
                        VCpriors,
                        out.numRefSamplesForPrior,
                    )
                },
            )
        }
    }
}

pub use output::{makeVCFHeader, makeVCFWriter, writeHeader, HeaderArguments};
mod output {
    use crate::{
        gatk_vcf_constants::*,
        gatk_vcf_header_lines::{getFilterLine, GATKVCFHeaderLines},
        genotype_assignment_method::GenotypeAssignmentMethod,
        gvcf_writer::GVCFWriter,
        java_stack_trace::{AtJavaSite, Site},
        reference_confidence_mode::ReferenceConfidenceMode,
        reference_types::{Failure, HtsResult},
        sharding_vcf_writer::VariantContextWriter,
        variant_annotator_engine::VariantAnnotatorEngine,
    };
    use jni::{objects::JObject, JNIEnv};

    fn site(method: &'static str, line: i32) -> Site {
        Site::new(
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
            method,
            "HaplotypeCallerEngine.java",
            line,
        )
    }

    /// outputVCF is the caller's GATKPath. Only GVCF emission merges adjacent records.
    #[allow(clippy::too_many_arguments)]
    pub fn makeVCFWriter(
        env: &mut JNIEnv,
        outputVCF: &JObject,
        readsDictionary: &JObject,
        createOutputVariantIndex: bool,
        createOutputVariantMD5: bool,
        sitesOnlyMode: bool,
        emitReferenceConfidence: ReferenceConfidenceMode,
        GVCFGQBands: &JObject,
        floorBlocks: bool,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        crate::utils::nonNull(outputVCF)?;
        crate::utils::nonNull(readsDictionary)?;
        // GATKPath.toPath invokes the HtsPath superclass non-virtually.
        // Check the erased JNI receiver before crossing that boundary.
        if !env.is_instance_of(outputVCF, "htsjdk/io/HtsPath")? {
            return Err(Failure(
                3,
                "java.lang.ClassCastException: Expected an HtsPath".into(),
            ));
        }
        let mut options = Vec::with_capacity(2);
        if createOutputVariantIndex {
            options.push("INDEX_ON_THE_FLY");
        }
        if sitesOnlyMode {
            options.push("DO_NOT_WRITE_GENOTYPES");
        }
        env.with_local_frame(32, |env| -> HtsResult<Box<dyn VariantContextWriter>> {
            let path = crate::gatk_path::toPath(env, outputVCF)
                .at_pending(env, site("makeVCFWriter", 503))?;
            let writer = crate::gatk_variant_context_utils::createVCFWriter(
                env,
                &path,
                readsDictionary,
                createOutputVariantMD5,
                &options,
            )
            .at_pending(env, site("makeVCFWriter", 502))?;
            if emitReferenceConfidence == ReferenceConfidenceMode::GVCF {
                let writer = GVCFWriter::new(env, &writer, GVCFGQBands, floorBlocks)
                    .map_err(malformedBands)?;
                Ok(Box::new(writer))
            } else {
                Ok(Box::new(env.new_global_ref(writer)?))
            }
        })
    }

    fn malformedBands(error: Failure) -> Failure {
        let Some(message) = error.1.strip_prefix("java.lang.IllegalArgumentException: ") else {
            return error;
        };
        let text = format!("Argument GQBands has a bad value: are malformed: {message}");
        Failure(1, text).with_java_trace(
            "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
            &[site("makeVCFWriter", 513)],
        )
    }

    /// Header settings after HaplotypeCaller has resolved modes and phasing.
    pub struct HeaderArguments {
        pub emitReferenceConfidence: ReferenceConfidenceMode,
        pub annotateNumberOfAllelesDiscovered: bool,
        pub supportVariants: bool,
        pub doNotRunPhysicalPhasing: bool,
        pub flowAssemblyCollapseHKerSize: i32,
        pub filterAlleles: bool,
        pub dragstrParams: bool,
        pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
    }

    fn add(env: &mut JNIEnv, lines: &JObject, line: JObject) -> HtsResult<()> {
        env.call_method(lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
        Ok(())
    }
    fn addAll(env: &mut JNIEnv, lines: &JObject, more: &JObject) -> HtsResult<()> {
        env.call_method(lines, "addAll", "(Ljava/util/Collection;)Z", &[more.into()])?;
        Ok(())
    }
    const STANDARD: &str = "htsjdk/variant/vcf/VCFStandardHeaderLines";

    pub fn makeVCFHeader<'j>(
        env: &mut JNIEnv<'j>,
        sequenceDictionary: &JObject,
        defaultToolHeaderLines: &JObject,
        sampleSet: &JObject,
        annotationEngine: &mut VariantAnnotatorEngine,
        args: &HeaderArguments,
    ) -> HtsResult<JObject<'j>> {
        const POSTERIOR_FORMAT: &str = concat!(
            "(Ljava/lang/String;Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
            "Lhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V"
        );
        const DETERMINE_COLLAPSE_THRESHOLD: i32 = -1;
        env.with_local_frame_returning_local(64, |env| {
            let lines = env.new_object("java/util/HashSet", "()V", &[])?;
            addAll(env, &lines, defaultToolHeaderLines)?;
            let mut registry = GATKVCFHeaderLines::default();
            let genotyping = crate::genotyping_engine::getAppropriateVCFInfoHeaders(
                env,
                &mut registry,
                args.annotateNumberOfAllelesDiscovered,
            )?;
            addAll(env, &lines, &genotyping)?;
            let emit = args.emitReferenceConfidence != ReferenceConfidenceMode::NONE;
            let annotations = annotationEngine.getVCFAnnotationDescriptions(env, emit)?;
            addAll(env, &lines, &annotations)?;
            for id in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
                let line = registry.getInfoLine(env, id, false)?;
                add(env, &lines, line)?;
            }
            let keys = env.new_object_array(4, "java/lang/String", JObject::null())?;
            for (i, key) in ["GT", "GQ", "DP", "PL"].into_iter().enumerate() {
                let key = env.new_string(key)?;
                env.set_object_array_element(&keys, i as i32, key)?;
            }
            env.call_static_method(
                STANDARD,
                "addStandardFormatLines",
                "(Ljava/util/Set;Z[Ljava/lang/String;)Ljava/util/Set;",
                &[(&lines).into(), true.into(), (&keys).into()],
            )?;
            if args.supportVariants {
                for id in ["AC", "AF", "AN"] {
                    let key = env.new_string(id)?;
                    let line = env
                        .call_static_method(
                            STANDARD,
                            "getInfoLine",
                            "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                            &[(&key).into()],
                        )?
                        .l()?;
                    add(env, &lines, line)?;
                }
                let pp = registry.getFormatLine(env, PHRED_SCALED_POSTERIORS_KEY, false)?;
                add(env, &lines, pp)?;
                let pg = registry.getInfoLine(env, GENOTYPE_PRIOR_KEY, false)?;
                add(env, &lines, pg)?;
            }
            if !args.doNotRunPhysicalPhasing {
                for id in [
                    HAPLOTYPE_CALLER_PHASING_ID_KEY,
                    HAPLOTYPE_CALLER_PHASING_GT_KEY,
                ] {
                    let line = registry.getFormatLine(env, id, false)?;
                    add(env, &lines, line)?;
                }
                let key = env.new_string("PS")?;
                let ps = env
                    .call_static_method(
                        STANDARD,
                        "getFormatLine",
                        "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",
                        &[(&key).into()],
                    )?
                    .l()?;
                add(env, &lines, ps)?;
            }
            let lowQual = getFilterLine(env, LOW_QUAL_FILTER_NAME)?;
            add(env, &lines, lowQual)?;
            if args.flowAssemblyCollapseHKerSize > 0
                || args.flowAssemblyCollapseHKerSize == DETERMINE_COLLAPSE_THRESHOLD
            {
                let collapsed = registry.getInfoLine(env, EXT_COLLAPSED_KEY, false)?;
                add(env, &lines, collapsed)?;
            }
            if args.filterAlleles {
                let fp = registry.getInfoLine(env, POSSIBLE_FP_ADJACENT_TP_KEY, false)?;
                add(env, &lines, fp)?;
            }
            if emit {
                let extra = crate::reference_confidence_model::getVCFHeaderLines(env)?;
                addAll(env, &lines, &extra)?;
            }
            if args.dragstrParams {
                let extra = crate::dragstr_variant_context_annotations::vcfHeaderLines(env)?;
                addAll(env, &lines, &extra)?;
            }
            if args.genotypeAssignmentMethod
                == GenotypeAssignmentMethod::USE_POSTERIOR_PROBABILITIES
            {
                let count = env
                    .get_static_field(
                        "htsjdk/variant/vcf/VCFHeaderLineCount",
                        "G",
                        "Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
                    )?
                    .l()?;
                let ty = env
                    .get_static_field(
                        "htsjdk/variant/vcf/VCFHeaderLineType",
                        "Float",
                        "Lhtsjdk/variant/vcf/VCFHeaderLineType;",
                    )?
                    .l()?;
                for (id, description) in [
                    ("GP", "genotype posterior in Phred Scale"),
                    (GENOTYPE_PRIOR_KEY, "genotype priors in Phred Scale"),
                ] {
                    let key = env.new_string(id)?;
                    let doc = env.new_string(description)?;
                    let line = env.new_object(
                        "htsjdk/variant/vcf/VCFFormatHeaderLine",
                        POSTERIOR_FORMAT,
                        &[(&key).into(), (&count).into(), (&ty).into(), (&doc).into()],
                    )?;
                    add(env, &lines, line)?;
                }
            }
            let header = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;Ljava/util/Set;)V",
                &[(&lines).into(), sampleSet.into()],
            )?;
            env.call_method(
                &header,
                "setSequenceDictionary",
                "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                &[sequenceDictionary.into()],
            )?;
            Ok(header)
        })
    }

    pub fn writeHeader(
        env: &mut JNIEnv,
        vcfWriter: &mut dyn VariantContextWriter,
        sequenceDictionary: &JObject,
        defaultToolHeaderLines: &JObject,
        sampleSet: &JObject,
        annotationEngine: &mut VariantAnnotatorEngine,
        args: &HeaderArguments,
    ) -> HtsResult<()> {
        let header = makeVCFHeader(
            env,
            sequenceDictionary,
            defaultToolHeaderLines,
            sampleSet,
            annotationEngine,
            args,
        )
        .at_pending(env, site("writeHeader", 595))?;
        let header = env.auto_local(header);
        vcfWriter
            .writeHeader(env, &header)
            .at_pending(env, site("writeHeader", 595))
    }
}

#[cfg(feature = "jdk-math")]
pub fn getStandardHaplotypeCallerAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation", "StandardHCAnnotation"]
}

#[cfg(feature = "jdk-math")]
pub fn filterReferenceConfidenceAnnotations(
    plugin: &mut crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
) {
    let map = plugin.resolvedInstancesMut();
    map.insert("StrandBiasBySample", "StrandBiasBySample");
    for incompatible in [
        "ChromosomeCounts",
        "FisherStrand",
        "StrandOddsRatio",
        "QualByDepth",
    ] {
        map.remove(incompatible);
    }
}

#[cfg(feature = "jdk-math")]
impl crate::haplotype_caller_argument_collection::HaplotypeCallerArgumentCollection<'_> {
    pub fn emitReferenceConfidence(&self) -> bool {
        self.assemblyArgs.emitReferenceConfidence
            != crate::reference_confidence_mode::ReferenceConfidenceMode::NONE
    }
    /// Called only after selecting samples from the merged BAM header.
    pub fn validateAndInitializeArgs(&mut self, sampleCount: i32) -> HtsResult<()> {
        use crate::java_stack_trace::Site;
        const ENGINE: &str = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine";
        let site = |line| Site::new(ENGINE, "validateAndInitializeArgs", "HaplotypeCallerEngine.java", line);
        if self.standardArgs.genotypeArgs.samplePloidy
            != crate::homo_sapiens_constants::DEFAULT_PLOIDY
        {
            self.doNotRunPhysicalPhasing = true;
        }
        if self.emitReferenceConfidence() {
            if self.dontGenotype {
                return Err(Failure(
                    2,
                    "You cannot request gVCF output and 'do not genotype' at the same time".into(),
                ));
            }
            self.standardArgs.genotypeArgs.standardConfidenceForCalling = -0.0;
            self.standardArgs.annotateAllSitesWithPLs = true;
        } else {
            self.doNotRunPhysicalPhasing = true;
        }

        if self.standardArgs.CONTAMINATION_FRACTION_FILE.is_some() {
            return Err(Failure(2, "Ordinary assembly does not yet load sample contamination files".into()));
        }
        let minimum = crate::quality_utils::MIN_USABLE_Q_SCORE;
        if self.assemblyArgs.likelihoodArgs.BASE_QUALITY_SCORE_THRESHOLD < minimum {
            let message = format!("java.lang.IllegalArgumentException: BASE_QUALITY_SCORE_THRESHOLD must be greater than or equal to {minimum} (QualityUtils.MIN_USABLE_Q_SCORE)");
            let failure = Site::new("org.broadinstitute.hellbender.utils.Utils","validateArg","Utils.java",798)
                .native(Failure(3,message));
            return Err(site(403).native(failure));
        }
        if self.emitReferenceConfidence() && sampleCount != 1 {
            let message = concat!(
                "Argument emit-ref-confidence has a bad value: Can only be used in single sample mode currently. ",
                "Use the --sample-name argument to run on a single sample out of a multi-sample BAM file."
            );
            return Err(Failure(1,message.into()).with_java_trace(
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
                &[site(406)]));
        }
        if self.floorBlocks && !self.emitReferenceConfidence() {
            return Err(Failure(2,"floor-blocks refers to GVCF blocks, so reference confidence mode (emit-ref-confidence) must be specified.".into())
                .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException",&[site(410)]));
        }
        Ok(())
    }
}
