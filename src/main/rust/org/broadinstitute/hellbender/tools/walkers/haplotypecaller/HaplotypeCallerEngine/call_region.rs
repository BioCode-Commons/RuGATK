//! Ordinary HaplotypeCallerEngine.callRegion for local and Spark traversal.
//! The reference reader and PairHMM model persist across assembly regions.
#![allow(non_snake_case)]
use super::{assign::{RegionGenotyper, SampleViews}, caller_arguments::PairHMM, native_features::CallerOverlaps, BamOutput, CallerConfiguration};
use crate::{
    allele_likelihood_writer_native::AlleleLikelihoodWriter,
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::{
        annotateReadLikelihoodsWithRegionsCowWithAliases, AssemblyRegionReads, FinalizationOptions,
    },
    assembly_region::{AssemblyRegion as SourceRegion, AssemblyRegionWithReads, ReadBackedAssemblyRegion},
    assembly_region_native::AssemblyRegion,
    assembly_region_trimmer_native::{AssemblyRegionTrimmer, Result as TrimmingResult},
    base_vertex::GraphContext,
    called_haplotypes_native::MappedHaplotype,
    failure::{Failure, HtsResult},
    genotyping_data::sampleError,
    haplotype_caller_engine_native::{
        self as hc, AssembledRegion, AssemblyOptions, GenotypedRegion, NoVariationRegion,
        RegionPreparation,
    },
    haplotype_event_map_native::EventMap,
    indexed_sample_list::IndexedSampleList,
    pairhmm_likelihood_calculation_engine::ReadLikelihoodOptions,
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    pileup_detection_argument_collection::PileupDetectionArgumentCollection,
    read_threading_assembler_native::{AssembledEventMapVariants, ReadThreadingAssembler},
    reference_confidence_model::native::{ConfidenceError, RefVsAnyModel, ReferenceConfidenceModel, RegionPriors},
    reference_context_native::ReferenceContext,
    rms_mapping_quality_native::finalizeRawMQ,
    sample_list::SampleName,
    vector_logless_pairhmm_native::VectorLoglessPairHMM,
    variant_annotator_engine_native::reads::VariantAnnotatorEngine,
};
use ruhtsjdk::htsjdk::{io::HtsPath, samtools::SAMRecord, variant::variantcontext::VariantContext};
use std::{borrow::Cow, collections::HashMap};

// Only immutable data from the command and the reads header are shared.
// A task still owns its graph IDs, annotation warnings and numerical state.
pub(crate) struct CallerSetup<'a> {
    options: ReadLikelihoodOptions,
    samples: IndexedSampleList,
    caller: &'a AssemblyBasedCallerArgumentCollection,
    pileup: PileupDetectionArgumentCollection,
    finalization: FinalizationOptions,
    assembler: ReadThreadingAssembler,
    trimmer: AssemblyRegionTrimmer<'a>,
}

pub(crate) struct PartitionCaller<'a> {
    tool: &'a CallerConfiguration<'a>,
    setup: &'a CallerSetup<'a>,
    graphs: GraphContext,
    pairHMM: PairHMMLikelihoodCalculationEngine,
    // Utils.getRandomDataGenerator is distinct from the JVM reservoir/QD
    // stream. Keep it across regions and all custom-ploidy genotypers.
    contaminationRandom: Option<Box<commons_math::random::Well19937c>>,
    genotyper: RegionGenotyper<'a>,
    ploidyToGenotyperMap: HashMap<i32, RegionGenotyper<'a>>,
    annotator: VariantAnnotatorEngine,
    reference: &'a mut ReferenceContext,
    model: ReferenceConfidenceModel,
    snps: RefVsAnyModel,
}

fn confidenceError(e: ConfidenceError) -> Failure {
    match e {
        ConfidenceError::Failure(failure) => failure,
        ConfidenceError::Alignment(e) => {
            use crate::alignment_utils::AlignmentError::*;
            let class = match &e {
                IllegalArgument(_) => "java.lang.IllegalArgumentException",
                NegativeArraySize(_) => "java.lang.NegativeArraySizeException",
                ArrayIndexOutOfBounds(_) => "java.lang.ArrayIndexOutOfBoundsException",
                OutOfMemory => "java.lang.OutOfMemoryError",
            };
            crate::queryname_sam::exception(class, e)
        }
        ConfidenceError::Evidence(e) =>
            crate::queryname_sam::exception("java.lang.IllegalStateException", format!("{e:?}")),
    }
}

impl<'a> CallerSetup<'a> {
    pub(crate) fn new(tool: &CallerConfiguration<'a>) -> HtsResult<Self> {
        Self::newWithHistogram(tool, None)
    }

    pub(super) fn newWithHistogram(
        tool: &CallerConfiguration<'a>, histogram: Option<&str>,
    ) -> HtsResult<Self> {
        let names: Vec<_> = tool.samples.iter().map(|s| {
            Some(SampleName::from(s.encode_utf16().collect::<Vec<_>>()))
        }).collect();
        let samples = IndexedSampleList::fromCollection(Some(&names)).map_err(sampleError)?;
        let hcArgs = tool.hcArgs;
        let caller = &hcArgs.assemblyArgs;
        let mut assembler = caller.createReadThreadingAssembler()?;
        assembler.smithWatermanImplementation = hcArgs.smithWatermanImplementation;
        if let Some(raw) = histogram {
            assembler.setDebugHistogramOutput(raw.into());
        }
        let trimmer = AssemblyRegionTrimmer::new(
            tool.assemblyRegionArgs, Some(tool.readsHeader.getSequenceDictionary()),
        )?;
        let phred = hcArgs.phredScaledGlobalReadMismappingRate;
        let options = ReadLikelihoodOptions {
            log10globalReadMismappingRate: if phred < 0 { f64::NEG_INFINITY } else { f64::from(phred) * -0.1 },
            symmetricallyNormalizeAllelesToReference: !hcArgs.disableSymmetricNormalization,
            dynamicDisqualification: hcArgs.dynamicDisqualification,
            expectedErrorRatePerBase: hcArgs.expectedErrorRatePerBase,
            readDisqualificationScale: hcArgs.readDisqualificationScale,
        };
        let finalization = FinalizationOptions {
            errorCorrectReads: false,
            dontUseSoftClippedBases: caller.dontUseSoftClippedBases,
            minTailQuality: caller.minBaseQualityScore.wrapping_sub(1),
            correctOverlappingBaseQualities: !hcArgs.doNotCorrectOverlappingBaseQualities,
            softClipLowQualityEnds: caller.softClipLowQualityEnds,
            overrideSoftclipFragmentCheck: caller.overrideSoftclipFragmentCheck,
            trackHardclippedReads: false,
        };
        Ok(Self {
            samples, caller, assembler, trimmer, options, finalization,
            pileup: PileupDetectionArgumentCollection::default(),
        })
    }

    pub(crate) fn createLikelihoodCalculationEngine(
        &self,
        tool: &CallerConfiguration<'_>,
        resultsFile: Option<&HtsPath>,
        wrapHardwareFailure: bool,
    ) -> HtsResult<PairHMMLikelihoodCalculationEngine> {
        let hcArgs = tool.hcArgs;
        PairHMMLikelihoodCalculationEngine::newWithResultsFile(
            hcArgs.gcpHMM as i8, self.options, hcArgs.pcrErrorModel, tool.args.baseQualityScoreThreshold,
            hcArgs.disableCapReadQualitiesToMapQ, !self.caller.softClipLowQualityEnds,
            resultsFile,
            |pairHMM| Ok(match hcArgs.pairHMM {
                PairHMM::Exact => pairHMM.withLog10PairHMM(true),
                PairHMM::Original => pairHMM.withLog10PairHMM(false),
                PairHMM::Logless => pairHMM,
                PairHMM::FastestAvailable | PairHMM::Vector { .. } => {
                    // Both native variants use the same AVX kernel. The
                    // threaded version uses Rust workers, so an unsupported
                    // CPU rules out both, just as after both Java probes fail.
                    let openMP = !matches!(hcArgs.pairHMM, PairHMM::Vector { openMP: false });
                    match VectorLoglessPairHMM::tryNew(hcArgs.pairHMMNativeArgs, openMP) {
                        Ok(vector) => pairHMM.withVector(vector),
                        Err(_) if matches!(hcArgs.pairHMM, PairHMM::FastestAvailable) => {
                            if crate::command_line_program_native::warnEnabled() {
                                crate::gatk_annotation_plugin_native::warning("PairHMM", format_args!(
                                    concat!(
                                        "***WARNING: Machine does not have the AVX instruction set support needed for the accelerated AVX PairHmm. ",
                                        "Falling back to the MUCH slower LOGLESS_CACHING implementation!",
                                    )
                                ));
                            }
                            pairHMM
                        }
                        Err(message) if wrapHardwareFailure => return Err(Failure(
                            3, format!("org.broadinstitute.hellbender.exceptions.UserException$HardwareFeatureException: {message}"),
                        )),
                        Err(message) => return Err(Failure(2, message.to_owned())),
                    }
                }
            }),
        )
    }

    pub(super) fn printDebugHistograms(&self) -> HtsResult<()> {
        self.assembler.printDebugHistograms()
    }
}

impl<'a> PartitionCaller<'a> {
    pub(crate) fn new(
        tool: &'a CallerConfiguration<'a>,
        setup: &'a CallerSetup<'a>,
        openReference: impl FnOnce() -> HtsResult<&'a mut ReferenceContext>,
    ) -> HtsResult<Self> {
        Self::newWithResultsFile(tool, setup, None, openReference)
    }

    pub(super) fn newWithResultsFile(
        tool: &'a CallerConfiguration<'a>,
        setup: &'a CallerSetup<'a>,
        resultsFile: Option<&HtsPath>,
        openReference: impl FnOnce() -> HtsResult<&'a mut ReferenceContext>,
    ) -> HtsResult<Self> {
        let pairHMM = setup.createLikelihoodCalculationEngine(tool, resultsFile, false)?;
        Self::withPairHMM(tool, setup, pairHMM, openReference)
    }

    pub(crate) fn withPairHMM(
        tool: &'a CallerConfiguration<'a>,
        setup: &'a CallerSetup<'a>,
        pairHMM: PairHMMLikelihoodCalculationEngine,
        openReference: impl FnOnce() -> HtsResult<&'a mut ReferenceContext>,
    ) -> HtsResult<Self> {
        let hcArgs = tool.hcArgs;
        Ok(Self {
            tool, setup, pairHMM,
            contaminationRandom: tool.sampleContamination.as_ref()
                .map(|_| Box::new(crate::utils::newRandomDataGenerator())),
            graphs: GraphContext::default(),
            genotyper: RegionGenotyper::new(
                &tool.args, hcArgs, &tool.annotationPlan, tool.args.samplePloidy,
            ),
            ploidyToGenotyperMap: HashMap::new(),
            annotator: VariantAnnotatorEngine::default(),
            reference: openReference()?,
            model: ReferenceConfidenceModel::new(),
            snps: RefVsAnyModel::new(hcArgs.refModelDelQual, false),
        })
    }

    // The reference reader is owned by the local walker. Consuming the
    // caller releases its borrow before the next step of engine shutdown.
    pub(super) fn shutdown(
        mut self,
        mut bam: Option<BamOutput>,
        assembledEventMapVariants: Option<Box<AssembledEventMapVariants>>,
    ) -> HtsResult<()> {
        self.pairHMM.close()?;
        if let Some(output) = bam.as_mut() {
            output.close()?;
        }
        if let Some(output) = assembledEventMapVariants {
            (*output).close()?;
        }
        Ok(())
    }

    fn noVariation(
        &mut self,
        source: &SourceRegion,
        region: &mut AssemblyRegionReads<'_>,
        needsFinalization: bool,
        ploidy: i32,
        priors: Option<&RegionPriors<'_>>,
    ) -> HtsResult<Vec<VariantContext>> {
        if !self.tool.args.emitReferenceConfidence() { return Ok(Vec::new()); }
        hc::referenceModelForNoVariationWithFinalizationAndPriors(
            &mut self.model, &mut self.snps, &mut *self.reference,
            NoVariationRegion {
                region, header: source.getHeader(), span: source.getSpan(),
                sample: self.tool.samples[0], ploidy,
                mappingQualityThreshold: self.tool.hcArgs.mappingQualityThreshold,
                keepRG: self.tool.hcArgs.keepRG.as_deref(),
                indelInformativeDepthIndelSize: self.tool.hcArgs.indelSizeToEliminateInRefModel,
                finalization: &self.setup.finalization,
            },
            needsFinalization, true, priors,
        ).map_err(confidenceError)
    }

    pub(crate) fn callRegion(
        &mut self, mut source: AssemblyRegionWithReads<'_>, random: &mut dyn crate::utils::GaussianSource,
        populationPriors: Option<i32>,
    ) -> HtsResult<Vec<VariantContext>> {
        self.callRegionWithReads(
            &mut source, random, SAMRecord::clone, None, false,
            populationPriors.unwrap_or_default(), populationPriors.is_some(),
            None, None, None, None, None,
        )
    }

    /// The local iterator owns one Rc per read. Reuse the record after the
    /// last overlapping region, keeping shared reads immutable until then.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn callLocalRegion(
        &mut self,
        source: &mut ReadBackedAssemblyRegion<std::rc::Rc<SAMRecord>>,
        random: &mut dyn crate::utils::GaussianSource,
        features: Option<&mut hc::HaplotypeCallerFeatures>,
        forceCallFiltered: bool,
        numRefIfMissing: i32,
        overlaps: Option<&mut CallerOverlaps>,
        bam: Option<&mut BamOutput>,
        alleleLikelihoodWriter: Option<&mut AlleleLikelihoodWriter>,
        assemblyDebugOutStream: Option<&mut hc::AssemblyDebugOutStream>,
        assembledEventMapVariants: Option<&mut AssembledEventMapVariants>,
    ) -> HtsResult<Vec<VariantContext>> {
        self.callRegionWithReads(
            source, random, std::rc::Rc::unwrap_or_clone, features, forceCallFiltered,
            numRefIfMissing, false, overlaps, bam, alleleLikelihoodWriter,
            assemblyDebugOutStream, assembledEventMapVariants,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn callRegionWithReads<R>(
        &mut self,
        source: &mut ReadBackedAssemblyRegion<R>,
        random: &mut dyn crate::utils::GaussianSource,
        into_record: impl FnMut(R) -> SAMRecord,
        features: Option<&mut hc::HaplotypeCallerFeatures>,
        forceCallFiltered: bool,
        numRefIfMissing: i32,
        emptyPopulation: bool,
        overlaps: Option<&mut CallerOverlaps>,
        bam: Option<&mut BamOutput>,
        alleleLikelihoodWriter: Option<&mut AlleleLikelihoodWriter>,
        assemblyDebugOutStream: Option<&mut hc::AssemblyDebugOutStream>,
        assembledEventMapVariants: Option<&mut AssembledEventMapVariants>,
    ) -> HtsResult<Vec<VariantContext>>
    where
        R: std::ops::Deref<Target = SAMRecord> + std::borrow::Borrow<SAMRecord>,
    {
        let tool = self.tool;
        let emit = tool.args.emitReferenceConfidence();
        // Java obtains priors before testing activity or read count. An
        // active span with no reads also needs to query any given alleles.
        if tool.hcArgs.justDetermineActiveRegions ||
            !emit && tool.sampleNameToUse.is_none() && features.is_none() &&
                (!source.isActive() || source.size() == 0) {
            return Ok(Vec::new());
        }
        // Select on the untrimmed active span. A BED hitting only one
        // flank can set the ploidy for the whole central genotype call.
        let customPloidy = tool.ploidyRegions.getPloidyToUseAtThisSite(source.getSpan());
        let ploidy = if customPloidy == -1 { tool.args.samplePloidy } else { customPloidy };
        let mut selected = source.takeReads();
        let source: &SourceRegion = source;
        let header = source.getHeader();
        let prep = RegionPreparation {
            span: source.getSpan(), isActive: source.isActive(), readsHeader: header,
            sampleNameToUse: tool.sampleNameToUse,
            justDetermineActiveRegions: tool.hcArgs.justDetermineActiveRegions, forceCallFiltered,
        };
        let decision = match features {
            // Preserve activity evaluation's lookahead in the local walker.
            Some(features) => prep.prepareCallRegionWithFeatures(
                &mut selected, source.getPaddedSpan(), features,
            )?,
            None => prep.prepareCallRegionWithEmptyFeatures(&mut selected, emptyPopulation)?,
        };
        if !emit && !matches!(&decision, hc::RegionDecision::Assemble { .. }) {
            return Ok(Vec::new());
        }
        let mut region = AssemblyRegionReads {
            paddedSpan: source.getPaddedSpan(),
            // Only reads surviving --sample-name need mutable copies.
            // A neighbouring region may still use the same originals.
            reads: selected.into_iter().map(into_record).collect(),
            hardClippedPileupReads: Vec::new(), finalized: false,
        };
        let options = AssemblyOptions {
            caller: self.setup.caller, pileupDetectionArgs: &self.setup.pileup, maxMnpDistance: tool.hcArgs.maxMnpDistance,
            mappingQualityThreshold: tool.hcArgs.mappingQualityThreshold, keepRG: tool.hcArgs.keepRG.as_deref(),
            doNotCorrectOverlappingBaseQualities: tool.hcArgs.doNotCorrectOverlappingBaseQualities,
            dontGenotype: tool.args.dontGenotype, disableOptimizations: tool.hcArgs.disableOptimizations,
        };
        let assembled = prep.callRegionToAssemblyWithOutputs(
            decision, &mut region, &self.setup.samples, &options, &mut *self.reference, source.getPaddedSpan(),
            &self.setup.assembler, &self.setup.trimmer, &mut self.graphs, || Ok((Vec::new(), Vec::new())),
            |message| eprintln!("{message}"), assemblyDebugOutStream, assembledEventMapVariants,
        )?;
        let mut input = match assembled {
            AssembledRegion::NoCalls => return Ok(Vec::new()),
            AssembledRegion::ReferenceModelForNoVariation { VCpriors, needsFinalization } => {
                if !emit { return Ok(Vec::new()); }
                let priors = VCpriors.map(|rows| RegionPriors::new(rows, numRefIfMissing));
                return self.noVariation(
                    source, &mut region, needsFinalization, ploidy, priors.as_ref(),
                );
            }
            AssembledRegion::Genotype(input) => *input,
        };
        let mut likelihoods = input.computeReadLikelihoods(&mut self.pairHMM)?;
        // Output uses the original reads. The subsequent realignment
        // replaces some records and keeps the same likelihood columns.
        if let Some(writer) = alleleLikelihoodWriter {
            writer.writeAlleleLikelihoods(
                &tool.samples, input.assemblyResult.getHaplotypeList(), &likelihoods, &input.reads,
            )?;
        }
        let mut aliases = crate::allele_likelihoods_native::EvidenceAliases::default();
        input.realignReadsToTheirBestHaplotypeWithAliases(
            &likelihoods, self.setup.caller, self.setup.assembler.smithWatermanImplementation,
            bam.is_some().then_some(&mut aliases),
        )?;
        let hc::GenotypingInput {
            mut assemblyResult, fullReferenceWithPadding, paddedReferenceLoc, span, paddedSpan,
            reads: mut records, perSampleFilteredReadList, originalReads, givenAlleles, VCpriors,
        } = input;
        // Keep trimmed reads borrowed; the realigner already owns only the
        // replacements. Appending exclusions preserves all existing IDs.
        // Excluded read IDs are a contiguous suffix. Keep its bounds,
        // without allocating an index vector for each sample.
        let filtered = SampleViews::new(
            records.iter_mut().zip(perSampleFilteredReadList).map(|(sample, mut excluded)| {
                let first = sample.len();
                sample.append(&mut excluded);
                first..sample.len()
            }),
        );
        let maps = assemblyResult.takeEventMapsForGenotyping(
            &fullReferenceWithPadding, &paddedReferenceLoc, options.maxMnpDistance,
        )?;
        let haplotypes = assemblyResult.getHaplotypeList();
        let starts = EventMap::getEventStartPositions(&maps);
        // Likelihood rows and event maps follow the same assembly order.
        // Record it once instead of scanning every haplotype at every event.
        let mapped: Vec<_> = haplotypes.iter().zip(&maps).enumerate()
            .map(|(i, (hap, events))| MappedHaplotype::new(hap, events).withLikelihoodIndex(i))
            .collect();
        // A user-specified ploidy equal to the default still has a
        // separate deletion queue and allele-frequency calculator.
        // The annotation engine, unlike the genotyper, is shared.
        let genotyper = if customPloidy == -1 {
            &mut self.genotyper
        } else {
            self.ploidyToGenotyperMap.entry(customPloidy).or_insert_with(|| {
                RegionGenotyper::new(&tool.args, tool.hcArgs, &tool.annotationPlan, customPloidy)
            })
        };
        // Java tags the realigned likelihood reads before the first event,
        // even when the event set is empty. The filtered suffix is not tagged.
        if bam.is_some() {
            annotateReadLikelihoodsWithRegionsCowWithAliases(
                haplotypes, &likelihoods, &mut records, false, &span, &aliases,
            )?;
        }
        let called = genotyper.assignGenotypeLikelihoods(
            &tool.args, tool.hcArgs, &self.setup.samples, &tool.samples, header.getSequenceDictionary(),
            &mapped, &starts, &span, source.getPaddedSpan(), &givenAlleles, overlaps,
            VCpriors.as_deref(), &fullReferenceWithPadding, &paddedReferenceLoc,
            &mut likelihoods, &mut records, bam.is_some().then_some(&aliases), filtered.as_slice(),
            tool.sampleContamination.as_deref().zip(self.contaminationRandom.as_deref_mut()),
            &mut self.annotator, random,
        )?;
        drop((filtered, mapped, starts));
        if let Some(writer) = bam {
            hc::writeBamOutputForRegion(
                writer, haplotypes, &paddedReferenceLoc, called.getCalledHaplotypes(),
                assemblyResult.getReferenceHaplotype(), tool.hcArgs.disableOptimizations,
                (&likelihoods, &mut records), &span, emit,
            )?;
        }
        if !emit {
            drop((records, likelihoods));
            use crate::gatk_vcf_constants::{
                RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, MAPPING_QUALITY_DEPTH_DEPRECATED,
            };
            let mut calls = called.intoCalls();
            for vc in &mut calls {
                // The original finalizer returns its input unchanged when
                // there is no raw MQ. Leave the genotype buffers in place.
                if vc.hasAttribute(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY)
                    || vc.hasAttribute(MAPPING_QUALITY_DEPTH_DEPRECATED)
                {
                    *vc = finalizeRawMQ(vc)?.makeOwned()
                        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
                }
            }
            return Ok(calls);
        }
        // Keep the distinction between a missing panel and an active
        // panel with no matching sites. Index the padded query just once
        // for all calls and both flanks, preserving same-position records.
        let priors = VCpriors.map(|rows| RegionPriors::new(rows, numRefIfMissing));
        if !hc::containsCalls(called.getCalls())? {
            drop((records, likelihoods));
            return self.noVariation(source, &mut region, false, ploidy, priors.as_ref());
        }

        // normalizeAndFilter compacts active evidence in read order. Reuse
        // those records in place, removing rejected reads and the annotation
        // extras after the final event. Reference mode requires one sample.
        let mut evidence = records.pop().ok_or_else(|| Failure(3, "Missing sample reads".into()))?;
        drop(records);
        let indices = likelihoods[0].evidence();
        if indices.len() != evidence.len() {
            let mut id = 0;
            let mut next = indices.iter().copied().peekable();
            evidence.retain(|_| {
                let keep = next.peek() == Some(&id);
                if keep { next.next(); }
                id += 1;
                keep
            });
            if next.next().is_some() {
                return Err(Failure(3, "Invalid active read order".into()));
            }
        }
        // The much larger per-haplotype PairHMM matrices are no longer
        // needed while the model builds a call for every reference position.
        drop(likelihoods);
        // The center uses the realigned Cow records, the flanks use the
        // finalized untrimmed reads. Both are immutable views returned by
        // the same assembly and stay valid through confidence calculation.
        let original = AssemblyRegion {
            activeSpan: source.getSpan(), paddedSpan: source.getPaddedSpan(),
            isActive: source.isActive(), header, reads: originalReads,
        };
        // The previous trimming result was consumed by callRegionToAssembly.
        // Restore its already calculated spans; do not run the trimmer again.
        let trim = TrimmingResult::new(&original, tool.assemblyRegionArgs, span, paddedSpan)?;
        let support: Vec<_> = called.getCalledHaplotypes().iter()
            .map(|h| h.haplotype.asLikelihoodHaplotype()).collect();
        let result = hc::referenceModelForCalledRegionWithPloidy(
            &mut self.model, &mut self.snps, &mut *self.reference, &trim,
            GenotypedRegion {
                header, span: trim.variantSpan().unwrap(), paddedSpan: trim.paddedSpan().unwrap(),
                reads: &evidence, sample: tool.samples[0], ploidy,
                useSoftClippedBases: !self.setup.caller.overrideSoftclipFragmentCheck,
                indelInformativeDepthIndelSize: tool.hcArgs.indelSizeToEliminateInRefModel,
                refHaplotype: assemblyResult.getReferenceHaplotype().asLikelihoodHaplotype(),
                calledHaplotypes: &support, variantCalls: called.getCalls(),
            },
            tool.hcArgs.mappingQualityThreshold, tool.hcArgs.keepRG.as_deref(),
            // Each non-variant flank resolves its own overlap against the
            // global default, independently of the central genotyper.
            (!tool.ploidyRegions.ploidyRegions().is_empty()).then_some(&tool.ploidyRegions),
            tool.args.samplePloidy, priors.as_ref(),
        ).map_err(confidenceError)?;
        Ok(result.into_iter().map(Cow::into_owned).collect())
    }
}
