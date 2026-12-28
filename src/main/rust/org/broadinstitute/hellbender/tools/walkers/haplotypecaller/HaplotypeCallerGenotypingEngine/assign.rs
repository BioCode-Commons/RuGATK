//! Local and Spark HaplotypeCaller event loop. All samples in a partition use the caller's
//! ploidy, and per-read evidence IDs remain tied to the original sample rows.
#![allow(non_snake_case)]
use super::{caller_arguments::HaplotypeCallerArgumentCollection, native_features::CallerOverlaps};
use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    allele_likelihoods_native::{
        addNonReferenceAllele, newToOldAlleleIndexMap, MarginalizedReads, SampleEvidenceLikelihoods,
    },
    assembly_based_caller_utils_native::prepareSupportedAlleles,
    called_haplotypes_native::{CalledHaplotypeSet, CalledHaplotypes, MappedHaplotype},
    failure::{Failure, HtsResult},
    genotype_gvcfs_native::genotypingMath,
    genotyping_data::{sampleError, BorrowedReadLikelihoods, GenotypingData},
    genotyping_engine_native::GenotypingEngine,
    haplotype_caller_engine_native::InitializationArguments,
    haplotype_caller_genotyping_engine_native::{
        annotations::CallAnnotations, marginalizeForGenotypingFromReads, prepareEvent,
        prepareAnnotationFromReads, HaplotypeCallerGenotypingEngine,
    },
    haplotype_event_native::Event,
    homogeneous_ploidy_model::HomogeneousPloidyModel,
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    indexed_sample_list::IndexedSampleList,
    reference_confidence_utils_native::addNonRefSymbolicAllele,
    simple_interval::SimpleInterval,
    variant_annotator_engine_native::reads::{ReadEvidence, VariantAnnotatorEngine},
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMRecord, SAMSequenceDictionary},
    variant::variantcontext::{Allele, VariantContext},
};
use std::{borrow::Cow, collections::{BTreeSet, HashMap}, sync::Arc};

pub(super) use crate::variant_annotator_engine_native::reads::AnnotationPlan;

/// Single-sample Spark calls need only one matrix view and one evidence
/// slice. Keep those on the stack while preserving multi-sample order.
pub(super) enum SampleViews<T> {
    One([T; 1]),
    Many(Vec<T>),
}

impl<T> SampleViews<T> {
    pub(super) fn new(mut rows: impl ExactSizeIterator<Item = T>) -> Self {
        if rows.len() == 1 {
            if let Some(row) = rows.next() {
                return Self::One([row]);
            }
        }
        Self::Many(rows.collect())
    }

    fn as_mut_slice(&mut self) -> &mut [T] {
        match self {
            Self::One(row) => row,
            Self::Many(rows) => rows,
        }
    }

    pub(super) fn as_slice(&self) -> &[T] {
        match self {
            Self::One(row) => row,
            Self::Many(rows) => rows,
        }
    }
}

/// A sample's evidence is an ordered subset of its realigned and
/// filtered reads. Keep references alive only for the annotation pass
/// when later events must observe changes to the reads' XA tags.
fn withAnnotationReads<'r, T>(
    data: &[MarginalizedReads<'_>],
    groups: &[&'r [Cow<'_, SAMRecord>]],
    sampleReads: &mut Option<SampleViews<Vec<&'r SAMRecord>>>,
    annotate: impl FnOnce(&[&[&SAMRecord]]) -> HtsResult<T>,
) -> HtsResult<T> {
    let buffers = sampleReads.get_or_insert_with(|| {
        SampleViews::new(data.iter().map(|_| Vec::new()))
    }).as_mut_slice();
    for ((buffer, sample), &group) in buffers.iter_mut().zip(data).zip(groups) {
        buffer.clear();
        buffer.extend(sample.evidence().iter().map(|&i| group[i].as_ref()));
    }
    let views = SampleViews::new(buffers.iter().map(Vec::as_slice));
    annotate(views.as_slice())
}

pub(super) struct RegionGenotyper<'plan> {
    engine: GenotypingEngine,
    calculator: AlleleFrequencyCalculator,
    practicalAlleleCount: HashMap<(i32, i32), i32>,
    noCallAlleles: Arc<[Allele]>,
    plan: &'plan AnnotationPlan,
    samplePloidy: i32,
}

impl<'plan> RegionGenotyper<'plan> {
    pub(super) fn new(
        args: &InitializationArguments, hcArgs: &HaplotypeCallerArgumentCollection,
        plan: &'plan AnnotationPlan, samplePloidy: i32,
    ) -> Self {
        Self {
            engine: GenotypingEngine::new(
                hcArgs.outputMode,
                args.standardConfidenceForCalling,
                args.annotateAllSitesWithPLs,
            ),
            calculator: AlleleFrequencyCalculator::makeCalculator(
                hcArgs.snpHeterozygosity, hcArgs.heterozygosityStandardDeviation,
                hcArgs.indelHeterozygosity, samplePloidy, genotypingMath(),
            ),
            practicalAlleleCount: HashMap::new(),
            noCallAlleles: vec![Allele::NO_CALL; samplePloidy as usize].into(),
            plan,
            samplePloidy,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn assignGenotypeLikelihoods<'a>(
        &mut self,
        args: &InitializationArguments,
        hcArgs: &HaplotypeCallerArgumentCollection,
        samples: &IndexedSampleList,
        names: &[&str],
        dict: &SAMSequenceDictionary,
        haplotypes: &[MappedHaplotype<'a>],
        eventStarts: &BTreeSet<i32>,
        activeSpan: &SimpleInterval,
        paddedSpan: &SimpleInterval,
        givenAlleles: &[Event],
        mut overlaps: Option<&mut CallerOverlaps>,
        priors: Option<&[&VariantContext]>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        likelihoods: &mut [SampleEvidenceLikelihoods],
        records: &mut [Vec<Cow<'_, SAMRecord>>],
        bamAliases: Option<&crate::allele_likelihoods_native::EvidenceAliases>,
        filtered: &[std::ops::Range<usize>],
        mut contamination: Option<(&[f64], &mut commons_math::random::Well19937c)>,
        annotator: &mut VariantAnnotatorEngine,
        random: &mut dyn crate::utils::GaussianSource,
    ) -> HtsResult<CalledHaplotypes<'a>> {
        let model = IndependentSampleGenotypesModel::new();
        let ploidy = HomogeneousPloidyModel::new(Some(samples), self.samplePloidy)
            .map_err(sampleError)?;
        let emit = args.emitReferenceConfidence();
        let mut engine = HaplotypeCallerGenotypingEngine {
            genotypingEngine: &mut self.engine,
            alleleFrequencyCalculator: &self.calculator,
            genotypingModel: &model,
            maxAlternateAlleles: hcArgs.maxAlternateAlleles,
            annotateDiscovered: hcArgs.annotateDiscovered,
            genotypeAssignmentMethod: hcArgs.genotypeAssignmentMethod,
            usePosteriorProbabilitiesToCalculateQual: hcArgs.usePosteriorProbabilitiesToCalculateQual,
            referenceConfidenceMode: args.emitReferenceConfidence,
            snpHeterozygosity: hcArgs.snpHeterozygosity,
            indelHeterozygosity: hcArgs.indelHeterozygosity,
            dragstrParams: None,
            dontUseDragstrPriors: false,
            dragstrHetHomRatio: 2,
        };
        let mut annotations = CallAnnotations {
            annotationEngine: annotator,
            genotypeAnnotations: &self.plan.genotypeAnnotations,
            infoAnnotations: &self.plan.infoAnnotations,
            useRawAnnotations: emit,
            sequenceDictionary: dict,
            math: &genotypingMath(),
            random,
        };
        let mut called = CalledHaplotypeSet::default();
        let mut calls = Vec::new();
        // For ordinary output and Spark, the read slices and annotation
        // buffers live for the entire region. BAM-out alone mutates tags.
        let (shared, mut writable) = if bamAliases.is_some() {
            (None, Some(records))
        } else {
            (Some(SampleViews::new(records.iter().map(Vec::as_slice))), None)
        };
        let mut sampleReads = None;
        let mut warn = |s: &str| eprintln!("{s}");
        let length = dict.getSequence(activeSpan.getContig())
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?.getSequenceLength();
        for &loc in eventStarts.range(activeSpan.getStart()..=activeSpan.getEnd()) {
            let offset = loc - refLoc.getStart();
            let Some(event) = prepareEvent(
                haplotypes, loc, reference[offset as usize], hcArgs.disableSpanningEventGenotyping,
                self.samplePloidy, hcArgs.maxGenotypeCount,
                &mut self.practicalAlleleCount, |h| h.haplotype.getScore(), &mut warn,
            )? else { continue };
            let mut merged = event.mergedVC;
            let span = SimpleInterval::new(Some(merged.getContig()), merged.getStart(), merged.getEnd())
                .and_then(|x| x.expandWithinContig(hcArgs.informativeReadOverlapMargin, length))
                .map_err(|e| Failure(3, e.to_string()))?
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            let mapper = &event.alleleMapper;
            let mut alleles: Vec<_> = mapper.iter().map(|(a, _)| a.clone()).collect();
            let map = newToOldAlleleIndexMap(
                haplotypes.len(), mapper.iter().map(|(_, group)| group.iter().copied()),
                |h| h.indexIn(haplotypes),
                |h| String::from_utf8_lossy(h.haplotype.getBases()).into_owned(),
            )?;
            let local;
            let reads = if let Some(groups) = &shared {
                groups.as_slice()
            } else {
                let rows = writable.as_deref().expect("mutable BAM evidence");
                local = SampleViews::new(rows.iter().map(Vec::as_slice));
                local.as_slice()
            };
            let mut data = marginalizeForGenotypingFromReads(
                likelihoods, &map, reads, &span, false, false, false,
            )?;
            if let Some((fractions, stream)) = contamination.as_mut() {
                if fractions.len() != data.len() {
                    return Err(Failure(3, "Read and contamination sample counts differ".into()));
                }
                for ((sample, group), &fraction) in data.iter_mut().zip(reads).zip(*fractions) {
                    sample.contaminationDownsampling(&alleles, group, fraction, &mut **stream)?;
                }
            }
            if emit {
                merged = addNonRefSymbolicAllele(merged)?;
                addNonReferenceAllele(&mut data, &mut alleles, &Allele::NON_REF_ALLELE)?;
            }
            let call = {
                let matrices = SampleViews::new(data.iter().map(|sample| sample.sampleMatrix()));
                let ll = BorrowedReadLikelihoods { alleles: &alleles, matrices: matrices.as_slice() };
                let gl = GenotypingData::new(&ploidy, samples, &ll)?;
                engine.assignGenotypeLikelihoodsForEvent(
                    &gl, &merged, &self.noCallAlleles, reference, offset, None, givenAlleles, &mut warn,
                )?
            };
            let Some(call) = call else { continue };
            let (alleles, data) = prepareAnnotationFromReads(
                data, alleles, &map, reads, filtered, call.getAlleles(), &span, emit,
                hcArgs.useFilteredReadMapForAnnotations, contamination.is_some(),
            )?;
            let matrices = SampleViews::new(data.iter().map(|sample| sample.sampleMatrix()));
            // The untrimmed call is consumed by annotation. Stage only
            // informative evidence IDs and labels, preserving error order
            // and deferring all read mutations until annotation succeeds.
            let tags = bamAliases.map(|aliases| {
                (aliases, prepareSupportedAlleles(&call, &alleles, &data, reads, false))
            });
            let annotate = |views: &[&[&SAMRecord]]| {
                let evidence = ReadEvidence {
                    likelihoods: BorrowedReadLikelihoods {
                        alleles: &alleles, matrices: matrices.as_slice(),
                    },
                    sampleNames: names,
                    reads: views,
                    isNaturalLog: false,
                };
                annotations.annotateCalledEventWithOverlaps(
                    call, &evidence, reference, refLoc, loc, &merged,
                    event.mergedAllelesListSizeBeforePossibleTrimming + usize::from(emit),
                    false, None, mapper, &mut warn,
                    |vc| match overlaps.as_deref_mut() {
                        Some(overlaps) => overlaps.annotateOverlaps(paddedSpan, vc, priors),
                        None => Ok(vc),
                    },
                )
            };
            let annotated = if let Some(groups) = &shared {
                withAnnotationReads(&data, groups.as_slice(), &mut sampleReads, annotate)?
            } else {
                withAnnotationReads(&data, reads, &mut None, annotate)?
            };
            calls.push(annotated.call);
            if let (Some((aliases, tags)), Some(rows)) = (tags, writable.as_deref_mut()) {
                tags?.applyWithAliases(rows, aliases)?;
            }
            for group in annotated.support {
                called.addGroup(group)?;
            }
        }
        CalledHaplotypes::finish(calls, called, !args.doNotRunPhysicalPhasing)
    }
}
