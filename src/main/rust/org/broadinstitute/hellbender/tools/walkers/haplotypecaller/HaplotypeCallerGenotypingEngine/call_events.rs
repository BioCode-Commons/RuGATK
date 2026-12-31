//! Ordered ordinary-HC event genotyping, using the existing native numerical
//! and annotation components. This module does not register a command or own
//! traversal. DRAGEN, contamination and BAM-output orchestration are separate
//! paths and must not be routed here by a future CLI without implementing them.
use super::{
    annotations::CallAnnotations, constructDragstrReferenceSTRAnalyzerIfNecessary,
    marginalizeForGenotyping, prepareEvent, prepareReadAlleleLikelihoodsForAnnotation,
    HaplotypeCallerGenotypingEngine,
};
use crate::{
    allele_likelihoods_native::{addNonReferenceAllele, newToOldAlleleIndexMap, SampleEvidenceLikelihoods},
    assembly_based_caller_utils_native::ActiveHaplotype,
    called_haplotypes_native::{CalledHaplotypeSet, CalledHaplotypes, MappedHaplotype},
    failure::{Failure, HtsResult},
    genotyping_data::{sampleError, BorrowedReadLikelihoods, GenotypingData},
    haplotype_event_map_native::{EventMap, HaplotypeAlignment},
    haplotype_event_native::Event,
    haplotype_native::Haplotype,
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    ploidy_model::PloidyModel,
    sample_list::SampleList,
    simple_interval::SimpleInterval,
    variant_annotator_engine_native::reads::ReadEvidence,
};
use ruhtsjdk::htsjdk::{samtools::SAMRecord, variant::variantcontext::Allele};
use std::{collections::{BTreeSet, HashMap}, sync::Arc};

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

/// Own rebuilt maps while retaining the original assembled haplotypes.
/// The returned called-haplotype support borrows this owner, so maps cannot be
/// discarded before phasing or reference-confidence calculations complete.
pub struct PreparedEventMaps<'h> {
    haplotypes: &'h [Haplotype],
    maps: Vec<EventMap>,
}
impl<'h> PreparedEventMaps<'h> {
    pub fn new(
        haplotypes: &'h [Haplotype],
        reference: &[u8],
        refLoc: &SimpleInterval,
        maxMnpDistance: i32,
    ) -> HtsResult<Self> {
        if haplotypes.is_empty() {
            return Err(invalid("haplotypes input should be non-empty and non-null"));
        }
        if reference.is_empty() {
            return Err(invalid("ref bytes input should be non-empty and non-null"));
        }
        if i64::from(refLoc.getEnd()) - i64::from(refLoc.getStart()) + 1 != reference.len() as i64 {
            return Err(invalid(" refLoc length must match ref bytes"));
        }
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        let maps = haplotypes.iter().map(|h| {
            EventMap::fromHaplotype(
                HaplotypeAlignment {
                    bases: h.getBases(),
                    cigar: h.getCigar().ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?,
                    alignmentStartHapwrtRef: h.getAlignmentStartHapwrtRef(),
                    collapsed: h.isCollapsed(),
                },
                reference, refLoc, maxMnpDistance,
            )
        }).collect::<HtsResult<Vec<_>>>()?;
        Ok(Self { haplotypes, maps })
    }

    pub fn mapped(&self) -> Vec<MappedHaplotype<'_>> {
        self.haplotypes.iter().zip(&self.maps)
            .map(|(h, e)| MappedHaplotype::new(h, e)).collect()
    }
}

/// Explicit inputs for the ordinary independent-sample model. Read matrices
/// contain log10 likelihoods in the original haplotype and sample order.
/// Filtered-read IDs index the same read arrays as the active likelihood IDs.
pub struct OrdinaryGenotypingOptions {
    pub samplePloidy: i32,
    pub maxGenotypeCountToEnumerate: i32,
    pub informativeReadOverlapMargin: i32,
    pub disableSpanningEventGenotyping: bool,
    pub emitReferenceConfidence: bool,
    pub useFilteredReadMapForAnnotations: bool,
    pub doPhysicalPhasing: bool,
}

impl HaplotypeCallerGenotypingEngine<'_, IndependentSampleGenotypesModel> {
    /// Complete the ordered event loop for ordinary HC. The caller must rebuild
    /// EventMaps with PreparedEventMaps using the same reference/max-MNP distance.
    /// No variants or support sets are synthesized when the genotyper emits none.
    #[allow(clippy::too_many_arguments)]
    pub fn assignOrdinaryGenotypeLikelihoods<'h, R: std::borrow::Borrow<SAMRecord>>(
        &mut self,
        haplotypes: &[MappedHaplotype<'h>],
        readLikelihoods: &mut [SampleEvidenceLikelihoods],
        reads: &[&[R]],
        perSampleFilteredReadList: &[&[usize]],
        samples: &dyn SampleList,
        ploidyModel: &dyn PloidyModel,
        reference: &[u8],
        refLoc: &SimpleInterval,
        activeRegionWindow: &SimpleInterval,
        givenAlleles: &[Event],
        suspiciousLocations: &BTreeSet<i32>,
        options: &OrdinaryGenotypingOptions,
        annotations: &mut CallAnnotations<'_>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<CalledHaplotypes<'h>> {
        self.assignOrdinaryGenotypeLikelihoodsWithBam(
            haplotypes, readLikelihoods, reads, perSampleFilteredReadList, samples, ploidyModel,
            reference, refLoc, activeRegionWindow, givenAlleles, suspiciousLocations,
            options, annotations, warn, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn assignOrdinaryGenotypeLikelihoodsWithBam<'h, R: std::borrow::Borrow<SAMRecord>>(
        &mut self,
        haplotypes: &[MappedHaplotype<'h>],
        readLikelihoods: &mut [SampleEvidenceLikelihoods],
        reads: &[&[R]],
        perSampleFilteredReadList: &[&[usize]],
        samples: &dyn SampleList,
        ploidyModel: &dyn PloidyModel,
        reference: &[u8],
        refLoc: &SimpleInterval,
        activeRegionWindow: &SimpleInterval,
        givenAlleles: &[Event],
        suspiciousLocations: &BTreeSet<i32>,
        options: &OrdinaryGenotypingOptions,
        annotations: &mut CallAnnotations<'_>,
        warn: &mut impl FnMut(&str),
        mut bamReads: Option<&mut [&mut [SAMRecord]]>,
    ) -> HtsResult<CalledHaplotypes<'h>> {
        if haplotypes.is_empty() {
            return Err(invalid("haplotypes input should be non-empty and non-null"));
        }
        if samples.numberOfSamples() <= 0 || readLikelihoods.is_empty() {
            return Err(invalid("readLikelihoods input should be non-empty and non-null"));
        }
        if reference.is_empty() || i64::from(refLoc.getEnd()) - i64::from(refLoc.getStart()) + 1 != reference.len() as i64 {
            return Err(invalid(" refLoc length must match ref bytes"));
        }
        if !refLoc.contains(Some(activeRegionWindow)) {
            return Err(invalid("refLoc must contain activeRegionWindow"));
        }
        let sampleCount = samples.numberOfSamples() as usize;
        if readLikelihoods.len() != sampleCount || reads.len() != sampleCount
            || perSampleFilteredReadList.len() != sampleCount || options.samplePloidy <= 0 {
            return Err(invalid("Inconsistent sample dimensions or ploidy"));
        }
        for s in 0..sampleCount {
            if ploidyModel.samplePloidy(s as i32).map_err(sampleError)? != options.samplePloidy {
                return Err(invalid("Event ploidy differs from the ploidy model"));
            }
        }
        let sampleNames = (0..samples.numberOfSamples()).map(|s| {
            String::from_utf16(samples.getSample(s).map_err(sampleError)?)
                .map_err(|_| invalid("invalid UTF-16 sample name"))
        }).collect::<HtsResult<Vec<_>>>()?;
        let sampleNames: Vec<_> = sampleNames.iter().map(String::as_str).collect();
        let eventStarts = EventMap::getEventStartPositions(haplotypes.iter().map(ActiveHaplotype::getEventMap));
        let params = self.dragstrParams;
        let dragstrs = constructDragstrReferenceSTRAnalyzerIfNecessary(
            haplotypes.iter().flat_map(|h| h.getEventMap().getEvents())
                .map(|e| (e.refAllele(), e.altAllele())),
            reference, refLoc, &eventStarts, params, self.dontUseDragstrPriors,
        )?;
        let noCallAlleles: Arc<[Allele]> = vec![Allele::NO_CALL; options.samplePloidy as usize].into();
        let mut practicalAlleleCountForPloidy = HashMap::new();
        let mut supporting = CalledHaplotypeSet::default();
        let mut calls = Vec::new();
        for loc in eventStarts {
            if loc < activeRegionWindow.getStart() || loc > activeRegionWindow.getEnd() {
                continue;
            }
            let offset = loc.wrapping_sub(refLoc.getStart());
            let Some(mut event) = prepareEvent(
                haplotypes, loc, reference[offset as usize], options.disableSpanningEventGenotyping,
                options.samplePloidy, options.maxGenotypeCountToEnumerate,
                &mut practicalAlleleCountForPloidy, |h| h.haplotype.getScore(), &mut *warn,
            )? else { continue; };
            let map = newToOldAlleleIndexMap(
                haplotypes.len(), event.alleleMapper.iter().map(|(_, h)| h.iter().copied()),
                |h: &&MappedHaplotype<'_>| haplotypes.iter().position(|original| original.haplotype == h.haplotype),
                |h| String::from_utf8_lossy(h.haplotype.getBases()).into_owned(),
            )?;
            let interval = SimpleInterval::new(Some(event.mergedVC.getContig()), event.mergedVC.getStart(), event.mergedVC.getEnd())
                .map_err(|e| invalid(e))?;
            let sequence = annotations.sequenceDictionary.getSequence(interval.getContig())
                .ok_or_else(|| invalid(format!("Contig {} not found in provided dictionary", interval.getContig())))?;
            let overlap = interval.expandWithinContig(options.informativeReadOverlapMargin, sequence.getSequenceLength())
                .map_err(|e| invalid(e))?.ok_or_else(|| invalid("Variant overlap is outside its contig"))?;
            let mut projected = marginalizeForGenotyping(readLikelihoods, &map, reads, &overlap, false, false, false)?;
            let mut alleles: Vec<_> = event.alleleMapper.iter().map(|(a, _)| a.clone()).collect();
            if options.emitReferenceConfidence {
                event.mergedVC = crate::reference_confidence_utils_native::addNonRefSymbolicAllele(event.mergedVC)?;
                addNonReferenceAllele(&mut projected, &mut alleles, &Allele::NON_REF_ALLELE)?;
                event.mergedAllelesListSizeBeforePossibleTrimming += 1;
            }
            let matrices: Vec<_> = projected.iter().map(|s| s.sampleMatrix()).collect();
            let likelihoods = BorrowedReadLikelihoods { alleles: &alleles, matrices: &matrices };
            let data = GenotypingData::new(ploidyModel, samples, &likelihoods)?;
            let Some(call) = self.assignGenotypeLikelihoodsForEvent(
                &data, &event.mergedVC, &noCallAlleles, reference, offset, dragstrs.as_ref(), givenAlleles, warn,
            )? else { continue; };
            let (alleles, projected) = prepareReadAlleleLikelihoodsForAnnotation(
                projected, alleles, &map, reads, perSampleFilteredReadList, call.getAlleles(), &overlap,
                options.emitReferenceConfidence, options.useFilteredReadMapForAnnotations, false,
            )?;
            let matrices: Vec<_> = projected.iter().map(|s| s.sampleMatrix()).collect();
            let activeReads = projected.iter().zip(reads).map(|(sample, records)| {
                sample.evidence().iter().map(|&id| records.get(id).map(|read| read.borrow())
                    .ok_or_else(|| invalid("Missing read for annotation evidence")))
                    .collect::<HtsResult<Vec<_>>>()
            }).collect::<HtsResult<Vec<_>>>()?;
            let readSlices: Vec<_> = activeReads.iter().map(Vec::as_slice).collect();
            let evidence = ReadEvidence {
                likelihoods: BorrowedReadLikelihoods { alleles: &alleles, matrices: &matrices },
                sampleNames: &sampleNames, reads: &readSlices, isNaturalLog: false,
            };
            // XA uses the original call before annotateCalledEvent consumes it.
            // Only the private BAM copies are modified.
            if let Some(records) = bamReads.as_deref_mut() {
                crate::assembly_based_caller_utils_native::annotateReadLikelihoodsWithSupportedAlleles(
                    &call, &alleles, &projected, records, false,
                )?;
            }
            calls.push(annotations.annotateCalledEvent(
                call, &evidence, reference, refLoc, loc, &event.mergedVC,
                event.mergedAllelesListSizeBeforePossibleTrimming, suspiciousLocations.contains(&loc),
                params.zip(dragstrs.as_ref()), &event.alleleMapper, &mut supporting, warn,
            )?);
        }
        CalledHaplotypes::finish(calls, supporting, options.doPhysicalPhasing)
    }
}
