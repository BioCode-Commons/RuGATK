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

/// Called after the parser has validated explicit options and captured the
/// original command line, before verbosity or engine settings are applied.
pub(crate) fn customCommandLineValidation(
    env: &mut JNIEnv,
    hcArgs: &mut HaplotypeCallerArgumentCollection,
    options: &mut crate::gatk_tool::cli::Options,
    fields: &[crate::command_line_program::Argument],
    explicit: &[(&crate::command_line_program::Argument, Vec<String>)],
) -> HtsResult<()> {
    use crate::command_line_program::Cardinality;
    use crate::haplotype_caller_argument_collection::FLOW_GATK_MODE_LONG_NAME;
    use crate::java_stack_trace::AtJavaSite;
    let site = |line| Site::new(HC, "customCommandLineValidation", "HaplotypeCaller.java", line);
    let dragen = hcArgs.isDragenGATKMode().at(env, site(188))?;
    if dragen && hcArgs.isFlowBasedCallingMode() {
        return Err(Failure(2, "dragen mode and flow mode can't be both specified".into())
            .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException", &[site(189)]));
    }
    if dragen {
        return Err(Failure(2, "DRAGEN mode is not supported by this HaplotypeCaller implementation".into()));
    }
    if hcArgs.isFlowBasedCallingMode() {
        let pairs = hcArgs.flowMode.getNameValuePairs().at(env, site(205))?;
        crate::mode_argument_utils::setArgValues(
            env, fields, explicit, &pairs, FLOW_GATK_MODE_LONG_NAME,
            |env, field, values| {
                if let Cardinality::ReadFilter(meta) = field.cardinality {
                    options.read_filters.setArgumentValues(env, field, meta, values)?;
                } else if !hcArgs.bind(env, field, &values)? {
                    return Err(Failure(3, format!("java.lang.IllegalArgumentException: alias not found: {}", field.name)));
                }
                Ok(())
            },
        ).at(env, site(203))?;
    }
    Ok(())
}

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
    let annotations = GATKAnnotationPluginDescriptor::validateAndResolvePlugins(
        env,
        args,
        getDefaultVariantAnnotationGroups(),
    )?;
    Ok(selectVariantAnnotations(annotations, mode, filterAlleles))
}

fn selectVariantAnnotations(
    mut annotations: GATKAnnotationPluginDescriptor,
    mode: ReferenceConfidenceMode,
    filterAlleles: bool,
) -> GATKAnnotationPluginDescriptor {
    if filterAlleles {
        annotations.resolvedInstancesMut().insert(
            "HaplotypeFilteringAnnotation",
            "HaplotypeFilteringAnnotation",
        );
    }
    if mode != ReferenceConfidenceMode::NONE {
        engine::filterReferenceConfidenceAnnotations(&mut annotations);
    }
    annotations
}

pub fn buildAnnotationEngine(
    env: &mut JNIEnv,
    args: &impl GATKAnnotationArgumentCollection,
    mode: ReferenceConfidenceMode,
) -> HtsResult<VariantAnnotatorEngine> {
    let annotations = GATKAnnotationPluginDescriptor::validateAndResolvePlugins(
        env,
        args,
        getDefaultVariantAnnotationGroups(),
    )?;
    buildResolvedAnnotationEngine(annotations, mode, false)
}

pub(crate) fn buildResolvedAnnotationEngine(
    annotations: GATKAnnotationPluginDescriptor,
    mode: ReferenceConfidenceMode,
    filterAlleles: bool,
) -> HtsResult<VariantAnnotatorEngine> {
    let annotations = selectVariantAnnotations(annotations, mode, filterAlleles);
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
    assembly_based_caller_utils::createLikelihoodCalculationEngineWithFlow,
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
pub(crate) const HC: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller";
const ENGINE: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine";

/// Ordinary assembly with optional regional ploidies and haplotype outputs.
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
        let resolved = GATKAnnotationPluginDescriptor::validateAndResolvePlugins(
            env, annotations, getDefaultVariantAnnotationGroups(),
        )?;
        let mut annotationEngine = buildResolvedAnnotationEngine(
            resolved, mode, self.hcArgs.assemblyArgs.filterAlleles,
        )?;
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
        let mut features = crate::feature_manager::FeatureManager::new("HaplotypeCaller");
        let result = activity
            .traversal
            .withReads(env, reference, |env, reads, header| {
                if let Some(input) = hcArgs.standardArgs.genotypeArgs.supportVariants {
                    let path = crate::reference_types::text(env, reference, "toString")?;
                    features.addFrom(
                        env,
                        input.getFeaturePath(),
                        input.getTag(),
                        crate::genomicsdb_options::GenomicsDBOptions {
                            reference: Some(&path),
                            ..Default::default()
                        },
                        crate::feature_data_source::ReaderOrigin::LocusFeature,
                    )?;
                }
                let mut referenceReader = ReferenceFileSource::new(env, reference, false)?;
                let mut activitySource = ReferenceFileSource::new(env, reference, false)?;
                let result = Self::onTraversalStart(
                    env,
                    reads,
                    header,
                    &mut activitySource,
                    None,
                    &mut referenceReader,
                    hcArgs,
                    &activity,
                    &output,
                    &crate::gatk_tool::WriterArguments::default(),
                    &mut annotationEngine,
                    &mut features,
                    &mut 1124,
                );
                result
                    .and(activitySource.close(env))
                    .and(referenceReader.close(env))
            });
        result.and(features.close(env))
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        reads: &GATKTool<'j>,
        readsHeader: &JObject,
        reference: &mut ReferenceFileSource,
        filters: Option<
            &crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
        >,
        referenceReader: &mut ReferenceFileSource,
        mut hcArgs: HaplotypeCallerArgumentCollection,
        activity: &ActivityTraversal,
        output: &OutputArguments,
        writerArgs: &crate::gatk_tool::WriterArguments,
        annotationEngine: &mut VariantAnnotatorEngine,
        features: &mut crate::feature_manager::FeatureManager,
        doWorkLine: &mut i32,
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
        let buildEngine = |failure: Failure| {
            failure.at_callers(&[
                Site::new(HC, "buildHaplotypeCallerEngine", "HaplotypeCaller.java", 275),
                Site::new(HC, "onTraversalStart", "HaplotypeCaller.java", 266),
            ])
        };
        let ploidyRegions = engine::PloidyRegions::new(env, hcArgs.ploidyRegions, readsHeader)
            .map_err(buildEngine)?;
        let (selection, samples) = SampleSelection::initializeSamplesWithSet(
            env,
            readsHeader,
            hcArgs.sampleNameToUse.as_deref(),
        )?;
        let initialize = |failure: Failure, line| {
            buildEngine(failure.at_callers(&[
                Site::new(ENGINE, "initialize", "HaplotypeCallerEngine.java", line),
                Site::new(ENGINE, "<init>", "HaplotypeCallerEngine.java", 254),
            ]))
        };
        hcArgs
            .validateAndInitializeArgs(env, selection.samplesList.numberOfSamples(), &samples)
            .map_err(|failure| initialize(failure, 294))?;
        let emit = hcArgs.emitReferenceConfidence();
        let cfg = &hcArgs.assemblyArgs;
        let mode = cfg.emitReferenceConfidence;
        let genotyper =
            engine::initializeActiveRegionEvaluationGenotyperEngine(env, &hcArgs.standardArgs)
                .map_err(|failure| {
                    if hcArgs.standardArgs.genotypeArgs.snpHeterozygosity.is_none() {
                        initialize(failure, 297)
                    } else {
                        failure
                    }
                })?;
        let genotyper = engine::ActiveGenotypers::new(
            env, &ploidyRegions, genotyper, &hcArgs.standardArgs,
        )?;
        let mut localGenotypingEngine =
            HaplotypeCallerGenotypingEngine::new(env, &hcArgs.standardArgs, mode)?;
        let localEngines = engine::LocalGenotypingEngines::new(env, &ploidyRegions, &hcArgs)?;
        let isFlowBased = cfg.likelihoodArgs.likelihoodEngineImplementation
            != crate::read_likelihood_calculation_engine::Implementation::PairHMM;
        let mut model =
            ReferenceConfidenceModel::new(JdkMath::new(&vm)?, cfg.refModelDelQual, isFlowBased)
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
            || cfg.pileupDetectionArgs.usePileupDetection
        {
            return Err(Failure(
                2,
                "This configuration requires a different HaplotypeCaller assembly or output path"
                    .into(),
            ));
        }
        let mut haplotypeBAMWriter = crate::assembly_based_caller_utils::createBamWriter(
            env, cfg, writerArgs.createOutputBamIndex, writerArgs.createOutputBamMD5, readsHeader,
        ).map_err(|error| initialize(error, 324))?;
        let alleleLikelihoodWriter = crate::assembly_based_caller_utils::createAlleleLikelihoodWriter(
            env, cfg,
        ).map_err(|error| initialize(error, 325))?;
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
            applyBQD: hcArgs.applyBQD,
            applyFRD: hcArgs.applyFRD,
            maxEffectiveDepthAdjustment: hcArgs.maxEffectiveDepthAdjustment,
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
            let likelihoodCalculationEngine = createLikelihoodCalculationEngineWithFlow(
                env,
                &vm,
                &cfg.likelihoodArgs,
                &hcArgs.fbargs,
                !cfg.softClipLowQualityEnds,
                cfg.likelihoodArgs.likelihoodEngineImplementation,
            )
            .map_err(|failure| {
                if isFlowBased || cfg.likelihoodArgs.pairHMMIsNull {
                    initialize(failure, 337)
                } else {
                    failure
                }
            })?;
            let filterStepLikelihoodCalculationEngine = if hcArgs.stepwiseFiltering {
                use crate::haplotype_caller_argument_collection::STEPWISE_FITLERING_ARGUMENT;
                use crate::read_likelihood_calculation_engine::Implementation;
                // The selected scoring engine is constructed before these checks.
                let invalid = |message: String, line| {
                    let failure = Failure(2, message).with_java_trace(
                        "org.broadinstitute.hellbender.exceptions.UserException", &[],
                    );
                    initialize(failure, line)
                };
                if cfg.likelihoodArgs.likelihoodEngineImplementation == Implementation::FlowBased {
                    return Err(invalid(format!(
                        "'--{STEPWISE_FITLERING_ARGUMENT}' is specified but the selected likelihoods engine is FlowBased. This is invalid."
                    ), 343));
                }
                if !cfg.filterAlleles {
                    return Err(invalid(format!(
                        "'--{STEPWISE_FITLERING_ARGUMENT}' is specified, but allele filtering is disabled. Please enable allele filtering with '--flow-filter-alleles'"
                    ), 346));
                }
                Some(createLikelihoodCalculationEngineWithFlow(
                    env, &vm, &cfg.likelihoodArgs, &hcArgs.fbargs, !cfg.softClipLowQualityEnds,
                    Implementation::FlowBased,
                ).map_err(|error| initialize(error, 351))?)
            } else {
                None
            };
            let hcEngine = OrdinaryGenotyping {
                standardArgs: &mut hcArgs.standardArgs,
                localGenotypingEngine: &mut localGenotypingEngine,
                genotypingModel: &genotypingModel,
                options,
                likelihoodCalculationEngine,
                filterStepLikelihoodCalculationEngine,
                aligner: &mut aligner,
                readToHaplotypeSWParameters,
                annotationEngine,
                rankSum: &rank,
                referenceConfidence,
            };
            let mut caller = RegionCaller {
                haplotypeBAMWriter: haplotypeBAMWriter.as_mut(),
                alleleLikelihoodWriter: alleleLikelihoodWriter.as_ref(),
                alleleFilter: cfg.filterAlleles.then(|| crate::allele_filtering::AlleleFiltering::new(cfg)),
                hcArgs: regionArgs,
                genotyping,
                localEngines,
                hcEngine,
                referenceReader,
                features,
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
                    // The Rust helper spans both GATKTool.doWork calls. Only
                    // advance the diagnostic site after the writer is ready.
                    *doWorkLine = 1126;
                    activity.traverseWithGenotyper(
                        env,
                        reference,
                        reads,
                        readsHeader,
                        filters,
                        genotyper,
                        &mut caller,
                    )
                });
            result.and(caller.closeTool(env))
        })();
        let result = result.and(aligner.close(env).map_err(|e| Failure(3, e.to_string())));
        match haplotypeBAMWriter {
            Some(mut writer) => result.and(writer.close(env)),
            None => result,
        }
    }
}
/// An ordinary caller consumes regions in shard order. The single writer
/// stays open across regions so a hom-ref block can span a region boundary.
struct RegionCaller<'a, 'vm, 'cfg> {
    haplotypeBAMWriter: Option<&'a mut crate::haplotype_bam_writer::HaplotypeBAMWriter>,
    alleleLikelihoodWriter: Option<&'a crate::allele_likelihood_writer::AlleleLikelihoodWriter>,
    hcArgs: OrdinaryCallRegion<'a>,
    alleleFilter: Option<crate::allele_filtering::AlleleFiltering>,
    genotyping: GenotypingReadArguments<'a>,
    localEngines: engine::LocalGenotypingEngines<'a, 'cfg>,
    hcEngine: OrdinaryGenotyping<'a, 'vm, 'cfg>,
    referenceReader: &'a mut dyn ReferenceDataSource,
    features: &'a mut crate::feature_manager::FeatureManager,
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
            supportVariants: g.supportVariants.is_some(),
            doNotRunPhysicalPhasing: !self.hcEngine.options.doPhysicalPhasing,
            flowAssemblyCollapseHKerSize: self.hcArgs.assemblyEngine.flowAssemblyCollapseHKerSize,
            filterAlleles: self.alleleFilter.is_some(),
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
            // AssemblyRegionWalker supplies the padded span. A configured
            // source with no overlaps still applies the prior model.
            let priors = match self.hcEngine.standardArgs.genotypeArgs.supportVariants {
                Some(input) if !self.hcArgs.justDetermineActiveRegions => {
                    let source = self.features.lookupDataSource(
                        env,
                        input.getFeaturePath(),
                        input.getTag(),
                    )?;
                    let context = crate::feature_context::FeatureContext::new(
                        Some(source),
                        Some(region.getPaddedSpan()),
                    );
                    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
                    for vc in context.getValues(env)? {
                        invoke!(
                            env,
                            &list,
                            "add",
                            "(Ljava/lang/Object;)Z",
                            &[vc.as_obj().into()]
                        )?;
                    }
                    Some(list)
                }
                _ => None,
            };
            let calls = self.hcEngine.callRegionWithFiltering(
                env,
                region,
                &self.hcArgs,
                &self.genotyping,
                self.referenceReader,
                &self.selection,
                priors.as_ref(),
                self.alleleFilter.as_ref(),
                self.haplotypeBAMWriter.as_deref_mut(),
                self.alleleLikelihoodWriter,
                Some(&mut self.localEngines),
            ).map_err(|error| {
                const WALKER: &str = "org.broadinstitute.hellbender.engine.AssemblyRegionWalker";
                error.at_runtime(&[
                    Site::new(HC, "apply", "HaplotypeCaller.java", 284),
                    Site::new(WALKER, "processReadShard", "AssemblyRegionWalker.java", 200),
                    Site::new(WALKER, "traverse", "AssemblyRegionWalker.java", 173),
                ])
            })?;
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
