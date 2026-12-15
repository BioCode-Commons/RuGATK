//! HaplotypeCaller traversal and writer lifetime for ordinary assembly.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegion,
    gatk_annotation_argument_collection::GATKAnnotationArgumentCollection,
    gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    haplotype_caller_engine::{
        self as engine, ActivityConsumer, ActivityTraversal, GenotypingReadArguments,
        OrdinaryCallRegion, OrdinaryGenotyping, SampleSelection,
    },
    instance_method::invoke,
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_data_source::ReferenceDataSource,
    reference_types::{dictionary, Failure, HtsResult},
    sample_list::SampleList,
    sharding_vcf_writer::VariantContextWriter,
    variant_annotator_engine::VariantAnnotatorEngine,
};
use jni::{objects::JObject, JNIEnv};

pub fn getDefaultVariantAnnotationGroups() -> &'static [&'static str] {
    engine::getStandardHaplotypeCallerAnnotationGroups()
}

pub const fn useVariantAnnotations() -> bool {
    true
}

pub fn makeVariantAnnotations(
    env: &mut JNIEnv,
    args: &impl GATKAnnotationArgumentCollection,
    mode: ReferenceConfidenceMode,
    filterAlleles: bool,
) -> HtsResult<GATKAnnotationPluginDescriptor> {
    let mut annotations = GATKAnnotationPluginDescriptor::validateAndResolvePlugins(
        env,
        args,
        getDefaultVariantAnnotationGroups(),
    )?;
    if filterAlleles {
        annotations.resolvedInstancesMut().insert(
            "HaplotypeFilteringAnnotation",
            "HaplotypeFilteringAnnotation",
        );
    }
    if mode != ReferenceConfidenceMode::NONE {
        engine::filterReferenceConfidenceAnnotations(&mut annotations);
    }
    Ok(annotations)
}

pub fn buildAnnotationEngine(
    env: &mut JNIEnv,
    args: &impl GATKAnnotationArgumentCollection,
    mode: ReferenceConfidenceMode,
) -> HtsResult<VariantAnnotatorEngine> {
    let annotations = makeVariantAnnotations(env, args, mode, false)?;
    VariantAnnotatorEngine::new(
        &annotations,
        false,
        mode != ReferenceConfidenceMode::NONE,
        false,
        &Default::default(),
    )
}

pub struct OutputArguments<'a> {
    pub outputVCF: &'a JObject<'a>,
    pub createOutputVariantIndex: bool,
    pub createOutputVariantMD5: bool,
    pub outputSitesOnlyVCFs: bool,
    pub addOutputVCFCommandLine: bool,
    pub commandLine: &'a str,
}

use crate::{
    assembly_based_caller_utils::createLikelihoodCalculationEngine,
    assembly_region_trimmer::AssemblyRegionTrimmer,
    assembly_region_walker::ShardTraversal,
    gatk_tool::GATKTool,
    haplotype_caller_argument_collection::HaplotypeCallerArgumentCollection,
    haplotype_caller_genotyping_engine::{GenotypingOptions, HaplotypeCallerGenotypingEngine},
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    java_stack_trace::Site,
    mann_whitney_u::MannWhitneyU,
    pairhmm::{jdk_math::JdkMath, Log10Math},
    reference_confidence_model::ReferenceConfidenceModel,
    reference_file_source::ReferenceFileSource,
};
const HC: &str = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller";
const ENGINE: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine";

/// Ordinary assembly with one ploidy, no auxiliary features and no BAM output.
/// All engine and writer settings come from the same arguments.
pub struct HaplotypeCaller<'a, 'cfg> {
    pub hcArgs: HaplotypeCallerArgumentCollection<'cfg>,
    pub traversal: ShardTraversal<'a>,
    pub output: OutputArguments<'a>,
}
impl HaplotypeCaller<'_, '_> {
    pub fn traverse(
        self,
        env: &mut JNIEnv,
        reference: &JObject,
        annotations: &impl GATKAnnotationArgumentCollection,
    ) -> HtsResult<()> {
        let mode = self.hcArgs.assemblyArgs.emitReferenceConfidence;
        let mut annotationEngine = buildAnnotationEngine(env, annotations, mode)?;
        let Self {
            hcArgs,
            traversal,
            output,
        } = self;
        let activity = ActivityTraversal {
            traversal,
            minBaseQualityScore: hcArgs.assemblyArgs.minBaseQualityScore,
            refModelDelQual: hcArgs.assemblyArgs.refModelDelQual,
            activeRegionAltMultiplier: hcArgs.activeRegionAltMultiplier,
        };
        activity
            .traversal
            .withReads(env, reference, |env, reads, header| {
                let mut referenceReader = ReferenceFileSource::new(env, reference, false)?;
                let result = Self::onTraversalStart(
                    env,
                    reads,
                    header,
                    reference,
                    &mut referenceReader,
                    hcArgs,
                    &activity,
                    &output,
                    &mut annotationEngine,
                );
                result.and(referenceReader.close(env))
            })
    }

    #[allow(clippy::too_many_arguments)]
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        reads: &GATKTool<'j>,
        readsHeader: &JObject,
        reference: &JObject,
        referenceReader: &mut ReferenceFileSource,
        mut hcArgs: HaplotypeCallerArgumentCollection,
        activity: &ActivityTraversal,
        output: &OutputArguments,
        annotationEngine: &mut VariantAnnotatorEngine,
    ) -> HtsResult<()> {
        let vm = env.get_java_vm()?;
        let dict = dictionary(env, readsHeader)?;
        let dragstrParams = crate::dragstr_param_utils::parse(
            env,
            hcArgs.assemblyArgs.likelihoodArgs.dragstrParams.as_deref(),
        )?;
        let trimmer = AssemblyRegionTrimmer::new(
            activity.traversal.assemblyRegionArgs,
            Some(env.new_global_ref(&dict)?),
        )?;
        let (selection, samples) = SampleSelection::initializeSamplesWithSet(
            env,
            readsHeader,
            hcArgs.sampleNameToUse.as_deref(),
        )?;
        hcArgs
            .validateAndInitializeArgs(selection.samplesList.numberOfSamples())
            .map_err(|failure| {
                failure.at_runtime(&[
                    Site::new(ENGINE, "initialize", "HaplotypeCallerEngine.java", 294),
                    Site::new(ENGINE, "<init>", "HaplotypeCallerEngine.java", 254),
                    Site::new(
                        HC,
                        "buildHaplotypeCallerEngine",
                        "HaplotypeCaller.java",
                        275,
                    ),
                    Site::new(HC, "onTraversalStart", "HaplotypeCaller.java", 266),
                ])
            })?;
        let emit = hcArgs.emitReferenceConfidence();
        let cfg = &hcArgs.assemblyArgs;
        let mode = cfg.emitReferenceConfidence;
        let genotyper =
            engine::initializeActiveRegionEvaluationGenotyperEngine(env, &hcArgs.standardArgs)?;
        let mut localGenotypingEngine =
            HaplotypeCallerGenotypingEngine::new(env, &hcArgs.standardArgs, mode)?;
        let mut model =
            ReferenceConfidenceModel::new(JdkMath::new(&vm)?, cfg.refModelDelQual, false)
                .map_err(|e| Failure(3, e.into()))?;
        if !emit
            && annotationEngine
                .getInfoAnnotations()
                .filter(|name| *name != "AS_StrandBiasMutectAnnotation")
                .chain(annotationEngine.getGenotypeAnnotations())
                .any(|name| name.starts_with("AS_"))
        {
            return Err(Failure(
                2,
                "Allele-specific annotations are not yet supported in the VCF mode".into(),
            ));
        }
        if cfg.alleles.is_some()
            || cfg.bamOutputPath.is_some()
            || cfg.alleleLikelihoodMatrixPath.is_some()
            || cfg.pileupDetectionArgs.usePileupDetection
            || cfg.filterAlleles
            || cfg.flowAssemblyCollapseHKerSize != 0
        {
            return Err(Failure(
                2,
                "This configuration requires a different HaplotypeCaller assembly or output path"
                    .into(),
            ));
        }
        let mut assemblyEngine = cfg.createReadThreadingAssembler()?;
        assemblyEngine.setDanglingEndSWParameters(cfg.getDanglingEndSWParameters(env)?);
        let readArguments = cfg.assemblyReadArguments(!hcArgs.doNotCorrectOverlappingBaseQualities);
        let regionArgs = OrdinaryCallRegion {
            justDetermineActiveRegions: hcArgs.justDetermineActiveRegions,
            disableOptimizations: hcArgs.disableOptimizations,
            maxMnpDistance: cfg.maxMnpDistance,
            reads: &readArguments,
            softClipLowQualityEnds: cfg.softClipLowQualityEnds,
            assemblyEngine: &assemblyEngine,
            haplotypeToReferenceSWParameters: cfg.getHaplotypeToReferenceSWParameters(env)?,
            trimmer: &trimmer,
        };
        let genotyping = GenotypingReadArguments {
            mappingQualityThreshold: hcArgs.mappingQualityThreshold,
            keepRG: hcArgs.keepRG.as_deref(),
            dontGenotype: hcArgs.dontGenotype,
        };
        let options = GenotypingOptions {
            debugAssembly: false,
            disableSpanningEventGenotyping: hcArgs.disableSpanningEventGenotyping,
            informativeReadOverlapMargin: cfg.informativeReadOverlapMargin,
            useFilteredReadMapForAnnotations: hcArgs.useFilteredReadMapForAnnotations,
            doPhysicalPhasing: !hcArgs.doNotRunPhysicalPhasing,
            dragstrParams: dragstrParams.as_ref(),
            dragstrHetHomRatio: cfg.likelihoodArgs.dragstrHetHomRatio,
        };
        let referenceConfidence = emit.then_some(engine::ReferenceConfidenceOutput {
            model: &mut model,
            indelInformativeDepthIndelSize: hcArgs.indelSizeToEliminateInRefModel,
            useSoftClippedBases: !cfg.overrideSoftclipFragmentCheck,
            numRefSamplesForPrior: hcArgs.standardArgs.genotypeArgs.numRefIfMissing,
        });
        let math = Log10Math::new(JdkMath::new(&vm)?);
        let genotypingModel = IndependentSampleGenotypesModel::new(&math);
        let rank = MannWhitneyU::new(env)?;
        let readToHaplotypeSWParameters = cfg.getReadToHaplotypeSWParameters(env)?;
        let mut aligner = cfg.getAligner(env).map_err(|e| Failure(3, e.to_string()))?;
        let result = (|| {
            let likelihoodCalculationEngine = createLikelihoodCalculationEngine(
                env,
                &vm,
                &cfg.likelihoodArgs,
                !cfg.softClipLowQualityEnds,
            )?;
            let hcEngine = OrdinaryGenotyping {
                standardArgs: &mut hcArgs.standardArgs,
                localGenotypingEngine: &mut localGenotypingEngine,
                genotypingModel: &genotypingModel,
                options,
                likelihoodCalculationEngine,
                aligner: &mut aligner,
                readToHaplotypeSWParameters,
                annotationEngine,
                rankSum: &rank,
                referenceConfidence,
            };
            let mut caller = RegionCaller {
                hcArgs: regionArgs,
                genotyping,
                hcEngine,
                referenceReader,
                vcfWriter: None,
                selection,
            };
            let result = caller
                .writeHeader(
                    env,
                    &dict,
                    &samples,
                    output,
                    mode,
                    &hcArgs.GVCFGQBands,
                    hcArgs.floorBlocks,
                )
                .and_then(|()| {
                    activity.traverseWithGenotyper(
                        env,
                        reference,
                        reads,
                        readsHeader,
                        genotyper,
                        &mut caller,
                    )
                });
            result.and(caller.closeTool(env))
        })();
        result.and(aligner.close(env).map_err(|e| Failure(3, e.to_string())))
    }
}
/// An ordinary caller consumes regions in shard order. The single writer
/// stays open across regions so a hom-ref block can span a region boundary.
struct RegionCaller<'a, 'vm, 'cfg> {
    hcArgs: OrdinaryCallRegion<'a>,
    genotyping: GenotypingReadArguments<'a>,
    hcEngine: OrdinaryGenotyping<'a, 'vm, 'cfg>,
    referenceReader: &'a mut dyn ReferenceDataSource,
    vcfWriter: Option<Box<dyn VariantContextWriter>>,
    selection: SampleSelection,
}

impl<'a, 'vm, 'cfg> RegionCaller<'a, 'vm, 'cfg> {
    #[allow(clippy::too_many_arguments)]
    fn writeHeader(
        &mut self,
        env: &mut JNIEnv,
        dict: &JObject,
        samples: &JObject,
        args: &OutputArguments,
        mode: ReferenceConfidenceMode,
        gqBands: &[i32],
        floorBlocks: bool,
    ) -> HtsResult<()> {
        let bands = if mode == ReferenceConfidenceMode::GVCF {
            let list = env.new_object(
                "java/util/ArrayList",
                "(I)V",
                &[(gqBands.len() as i32).into()],
            )?;
            for &gq in gqBands {
                let i = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[gq.into()],
                    )?
                    .l()?;
                let i = env.auto_local(i);
                invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[(&*i).into()])?;
            }
            list
        } else {
            JObject::null()
        };
        let writer = engine::makeVCFWriter(
            env,
            args.outputVCF,
            dict,
            args.createOutputVariantIndex,
            args.createOutputVariantMD5,
            args.outputSitesOnlyVCFs,
            mode,
            &bands,
            floorBlocks,
        )?;
        let writer = self.vcfWriter.insert(writer);
        let defaults = crate::gatk_tool::getDefaultToolVCFHeaderLines(
            env,
            args.addOutputVCFCommandLine,
            "HaplotypeCaller",
            args.commandLine,
        )?;
        let g = &self.hcEngine.standardArgs.genotypeArgs;
        let header = engine::HeaderArguments {
            emitReferenceConfidence: mode,
            annotateNumberOfAllelesDiscovered: g.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED,
            supportVariants: false,
            doNotRunPhysicalPhasing: !self.hcEngine.options.doPhysicalPhasing,
            flowAssemblyCollapseHKerSize: 0,
            filterAlleles: false,
            dragstrParams: self.hcEngine.options.dragstrParams.is_some(),
            genotypeAssignmentMethod: g.genotypeAssignmentMethod,
        };
        engine::writeHeader(
            env,
            writer.as_mut(),
            dict,
            &defaults,
            samples,
            self.hcEngine.annotationEngine,
            &header,
        )
    }
    fn closeTool(mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let result = match self.vcfWriter.as_mut() {
            Some(writer) => writer.close(env),
            None => Ok(()),
        };
        result.and(self.hcEngine.likelihoodCalculationEngine.close(env))
    }
}
impl ActivityConsumer for RegionCaller<'_, '_, '_> {
    fn apply(&mut self, env: &mut JNIEnv, region: AssemblyRegion) -> HtsResult<()> {
        let writer = self
            .vcfWriter
            .as_mut()
            .ok_or_else(|| Failure(3, "Missing HaplotypeCaller writer".into()))?;
        env.with_local_frame(160, |env| -> HtsResult<()> {
            let calls = self.hcEngine.callRegion(
                env,
                region,
                &self.hcArgs,
                &self.genotyping,
                self.referenceReader,
                &self.selection,
                None,
            )?;
            let it = invoke!(env, &calls, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(64, |env| -> HtsResult<()> {
                    let vc = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    writer.add(env, &vc)
                })?;
            }
            Ok(())
        })
    }
}
