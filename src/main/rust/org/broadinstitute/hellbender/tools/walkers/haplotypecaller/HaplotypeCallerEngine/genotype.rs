//! Ordinary assembled-region likelihood, realignment and event-genotyping owner.
//! The traversal retains the original finalized region for reference flanks;
//! this owner keeps the realigned center records and original haplotype indices.
use super::GenotypingInput;
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    failure::{Failure, HtsResult},
    haplotype_caller_genotyping_engine_native::{
        annotations::CallAnnotations,
        call_events::{OrdinaryGenotypingOptions, PreparedEventMaps},
        HaplotypeCallerGenotypingEngine,
    },
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    ploidy_model::PloidyModel,
    sample_list::SampleList,
};
use ruhtsjdk::htsjdk::{samtools::SAMRecord, variant::variantcontext::VariantContext};
use std::collections::BTreeSet;

pub struct GenotypedCalls {
    pub calls: Vec<VariantContext>,
    /// Original assembly-list indices in the called-haplotype set's order.
    pub calledHaplotypeIndices: Vec<usize>,
    /// Keep full haplotype likelihoods for downstream BAM evidence handling.
    pub readLikelihoods: Vec<SampleEvidenceLikelihoods>,
}

impl GenotypingInput<'_> {
    #[allow(clippy::too_many_arguments)]
    pub fn genotypeOrdinary(
        &mut self,
        likelihoodEngine: &mut PairHMMLikelihoodCalculationEngine,
        caller: &AssemblyBasedCallerArgumentCollection,
        genotyper: &mut HaplotypeCallerGenotypingEngine<'_, IndependentSampleGenotypesModel>,
        samples: &dyn SampleList,
        ploidyModel: &dyn PloidyModel,
        maxMnpDistance: i32,
        suspiciousLocations: &BTreeSet<i32>,
        options: &OrdinaryGenotypingOptions,
        annotations: &mut CallAnnotations<'_>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<GenotypedCalls> {
        self.genotypeOrdinaryWithBam(
            likelihoodEngine, caller, genotyper, samples, ploidyModel, maxMnpDistance,
            suspiciousLocations, options, annotations, warn, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn genotypeOrdinaryWithBam(
        &mut self,
        likelihoodEngine: &mut PairHMMLikelihoodCalculationEngine,
        caller: &AssemblyBasedCallerArgumentCollection,
        genotyper: &mut HaplotypeCallerGenotypingEngine<'_, IndependentSampleGenotypesModel>,
        samples: &dyn SampleList,
        ploidyModel: &dyn PloidyModel,
        maxMnpDistance: i32,
        suspiciousLocations: &BTreeSet<i32>,
        options: &OrdinaryGenotypingOptions,
        annotations: &mut CallAnnotations<'_>,
        warn: &mut impl FnMut(&str),
        bam: Option<(&mut super::bamout::FileWriter, bool)>,
    ) -> HtsResult<GenotypedCalls> {
        let mut readLikelihoods = self.computeReadLikelihoods(likelihoodEngine)?;
        self.realignReadsToTheirBestHaplotype(&readLikelihoods, caller)?;
        let haplotypes = self.assemblyResult.getHaplotypeList();
        let prepared = PreparedEventMaps::new(
            haplotypes, &self.fullReferenceWithPadding, &self.paddedReferenceLoc, maxMnpDistance,
        )?;
        let mapped = prepared.mapped();
        if self.reads.len() != self.perSampleFilteredReadList.len() {
            return Err(Failure(3, "Inconsistent assembled/filtered sample lists".into()));
        }
        // Append assembly-filtered records to each indexed read view. HMM IDs
        // still address exactly the original retained prefix. All references
        // point to the real records, including their transient HMM qualities.
        let reads: Vec<Vec<&SAMRecord>> = self.reads.iter().zip(&self.perSampleFilteredReadList)
            .map(|(kept, filtered)| kept.iter().chain(filtered).map(|r| r.as_ref()).collect())
            .collect();
        let filteredIds: Vec<Vec<usize>> = self.reads.iter().zip(&self.perSampleFilteredReadList)
            .map(|(kept, filtered)| (kept.len()..kept.len()+filtered.len()).collect()).collect();
        let readSlices: Vec<_> = reads.iter().map(Vec::as_slice).collect();
        let filteredSlices: Vec<_> = filteredIds.iter().map(Vec::as_slice).collect();
        // Retain each sample's evidence IDs including the filtered suffix.
        // Only BAM output needs mutable copies for AR, CR and XA.
        let mut copies = bam.as_ref().map(|_| {
            reads.iter().map(|group| group.iter().copied().cloned().collect::<Vec<_>>())
                .collect::<Vec<_>>()
        });
        let mut output = copies.as_mut().map(|groups| {
            groups.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>()
        });
        if let Some(records) = output.as_deref_mut() {
            crate::assembly_based_caller_utils_native::annotateReadLikelihoodsWithRegions(
                haplotypes, &readLikelihoods, records, false, &self.span,
            )?;
        }
        let called = genotyper.assignOrdinaryGenotypeLikelihoodsWithBam(
            &mapped, &mut readLikelihoods, &readSlices, &filteredSlices, samples, ploidyModel,
            &self.fullReferenceWithPadding, &self.paddedReferenceLoc, &self.span,
            &self.givenAlleles, suspiciousLocations, options, annotations, warn,
            output.as_deref_mut(),
        )?;
        let (calls, supporting) = called.intoParts();
        let calledHaplotypeIndices = supporting.iter().map(|h| {
            haplotypes.iter().position(|original| std::ptr::eq(original, h.haplotype))
                .ok_or_else(|| Failure(3, "Called haplotype does not belong to the assembly".into()))
        }).collect::<HtsResult<Vec<_>>>()?;
        if let (Some((writer, disable)), Some(records)) = (bam, copies.as_ref()) {
            let all = haplotypes.iter().collect::<Vec<_>>();
            let chosen = supporting.iter().map(|h| h.haplotype).collect::<Vec<_>>();
            let evidence = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            super::writeBamOutput(
                writer, &all, &self.paddedReferenceLoc, &chosen,
                self.assemblyResult.getReferenceHaplotype(), disable,
                (&readLikelihoods, &evidence), &self.span,
            )?;
        }
        Ok(GenotypedCalls {calls, calledHaplotypeIndices, readLikelihoods})
    }
}
