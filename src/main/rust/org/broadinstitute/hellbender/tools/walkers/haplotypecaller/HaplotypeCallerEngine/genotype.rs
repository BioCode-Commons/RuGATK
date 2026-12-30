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
        let called = genotyper.assignOrdinaryGenotypeLikelihoods(
            &mapped, &mut readLikelihoods, &readSlices, &filteredSlices, samples, ploidyModel,
            &self.fullReferenceWithPadding, &self.paddedReferenceLoc, &self.span,
            &self.givenAlleles, suspiciousLocations, options, annotations, warn,
        )?;
        let (calls, supporting) = called.intoParts();
        let calledHaplotypeIndices = supporting.iter().map(|h| {
            haplotypes.iter().position(|original| std::ptr::eq(original, h.haplotype))
                .ok_or_else(|| Failure(3, "Called haplotype does not belong to the assembly".into()))
        }).collect::<HtsResult<Vec<_>>>()?;
        Ok(GenotypedCalls {calls, calledHaplotypeIndices, readLikelihoods})
    }
}
