//! Single-sample ordinary reference confidence after region genotyping.
//! Original finalized records supply the flanks and no-call branch; the
//! center uses only the retained HMM evidence after read realignment.
use super::{
    containsCalls, referenceModelForCalledRegion, referenceModelForNoVariation,
    FinalizedAssemblyRegion, GenotypedCalls, GenotypedRegion, GenotypingInput,
};
use crate::{
    assembly_region_native::AssemblyRegion,
    failure::Failure,
    reference_confidence_model::native::{ConfidenceError, RefVsAnyModel, ReferenceConfidenceModel},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use std::borrow::Cow;

pub struct OrdinaryReferenceConfidenceOptions<'a> {
    pub sample: &'a str,
    pub ploidy: i32,
    pub mappingQualityThreshold: i32,
    pub keepRG: Option<&'a str>,
    pub useSoftClippedBases: bool,
    pub indelInformativeDepthIndelSize: i32,
}

impl GenotypingInput<'_> {
    pub fn referenceConfidenceOrdinary(
        &self,
        called: &GenotypedCalls,
        model: &mut ReferenceConfidenceModel,
        snps: &mut RefVsAnyModel,
        referenceReader: &mut ReferenceContext,
        options: &OrdinaryReferenceConfidenceOptions<'_>,
    ) -> Result<Vec<VariantContext>, ConfidenceError> {
        let fail = |message: &str| ConfidenceError::Failure(Failure(3, message.into()));
        if self.reads.len() != 1 || called.readLikelihoods.len() != 1 {
            return Err(fail("HC reference confidence requires exactly one sample"));
        }
        if !self.VCpriors.is_empty() {
            return Err(fail("Ordinary reference confidence does not apply posterior priors"));
        }
        if !containsCalls(&called.calls).map_err(ConfidenceError::Failure)? {
            // Filtering this borrowed view preserves the original record
            // objects; the assembled center must not replace this evidence.
            let mut reads: Vec<_> = self.originalReads.iter().collect();
            return referenceModelForNoVariation(
                model, snps, referenceReader,
                FinalizedAssemblyRegion {
                    header: self.originalHeader,
                    span: &self.originalSpan,
                    paddedSpan: &self.originalPaddedSpan,
                    reads: &mut reads,
                    sample: options.sample,
                    ploidy: options.ploidy,
                    mappingQualityThreshold: options.mappingQualityThreshold,
                    keepRG: options.keepRG,
                    useSoftClippedBases: options.useSoftClippedBases,
                    indelInformativeDepthIndelSize: options.indelInformativeDepthIndelSize,
                }, true,
            );
        }
        let original = AssemblyRegion {
            activeSpan: &self.originalSpan,
            paddedSpan: &self.originalPaddedSpan,
            isActive: self.originalIsActive,
            header: self.originalHeader,
            reads: self.originalReads,
        };
        let trimming = self.trimmingPlan.bind(&original).map_err(ConfidenceError::Failure)?;
        let haplotypes = self.assemblyResult.getHaplotypeList();
        let supporting = called.calledHaplotypeIndices.iter().map(|&i| {
            haplotypes.get(i).map(|h| h.asLikelihoodHaplotype())
                .ok_or_else(|| fail("Called haplotype index is outside its assembly"))
        }).collect::<Result<Vec<_>, _>>()?;
        let reads = called.readLikelihoods[0].evidence().iter().map(|&i| {
            self.reads[0].get(i).map(|r| r.as_ref())
                .ok_or_else(|| fail("HMM evidence index is outside its realigned sample"))
        }).collect::<Result<Vec<_>, _>>()?;
        let result = referenceModelForCalledRegion(
            model, snps, referenceReader, &trimming,
            GenotypedRegion {
                header: self.originalHeader,
                span: &self.span,
                paddedSpan: &self.paddedSpan,
                reads: &reads,
                sample: options.sample,
                ploidy: options.ploidy,
                useSoftClippedBases: options.useSoftClippedBases,
                indelInformativeDepthIndelSize: options.indelInformativeDepthIndelSize,
                refHaplotype: self.assemblyResult.getReferenceHaplotype().asLikelihoodHaplotype(),
                calledHaplotypes: &supporting,
                variantCalls: &called.calls,
            }, options.mappingQualityThreshold, options.keepRG,
        )?;
        Ok(result.into_iter().map(Cow::into_owned).collect())
    }
}
